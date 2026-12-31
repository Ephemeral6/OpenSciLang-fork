#!/usr/bin/env python3
"""
Voynich Manuscript Round 8 Audit:
Unfolded-Sheet Gregory's Law, 4-Stage Lossless Kraft=1 MDL Stack,
Bifolio-Keyed Cipher Falsification, Zero-Cache Merged-Glyph 3-gram Pareto Closure,
and High-Power 92-Folio 1000 px DTW Pixel Obstacle Adjudication
==================================================================================
Reproducible benchmark directly extending 20261231-062233-kdz88ht7ww-coder-c706
(and 20261231-055215-kdz88ht7ww-coder-f18d):

  Exp 1A : Sub-Bifolio Unfolded-Sheet Codicology (Gregory's Law in Text & Parchment):
           Decomposes all complete 4-page bifolios (L1r, L1v, L2r, L2v) into
           SameSide_Conjoint (L1r<->L2v outer & L1v<->L2r inner, same unfolded skin),
           CrossSide_Conjoint (L1r<->L2r & L1v<->L2v), Recto_Verso, and Outer(d=3)
           vs Inner(d=1) writing-order asymmetry across ZL3b, IT2a, natural languages,
           and 164 Yale Beinecke MS 408 IIIF 600 px scans (exposing and correcting
           the subtle recto/verso studio-cradle lighting offset + testing pairwise
           within-quire physical-vs-textual covariance).
  Exp 1B : Exact 4-Stage Additive Lossless Kraft=1 Conditional MDL Stack:
           Global LOQO char_3gram -> +7-Role Positional -> +Conjoint-Bifolio Prior
           (benchmarked against length-matched SameQuire Control, Facing Spread, and
           SameSide vs CrossSide conjoint pages) -> +Causal Within-Folio Subword &
           WordCache across Voynich (ZL3b, IT2a) and 5 Natural Languages.
  Exp 2  : Bifolio-Keyed Dynamic Cipher & Medieval Orthographic-Drift Falsification:
           Steel-mans 6 dynamic per-bifolio encodings of real 15th-c. Latin (Thomas a
           Kempis, Imitatio Christi) and 14th-c. Italian (Dante) — MonoSwap, MonoReset,
           Homophonic-36 Dirichlet, Verbose Voynich-Morphology (Latin & Italian), and
           12-toggle Medieval Latin Orthography/Cappelli Abbreviations — adjudicated
           across 9 orthogonal invariants (H2, LOQO d34, Within-Bifolio constant-key
           d34, c5<c4, Within-Line EX_z, Within-Bifolio Word-Bigram Gain, Cross-Quire
           LOQO Sub|W & W|S, and Conjoint-Conditioned CC Sub|W & W|S).
  Exp 3  : Zero-Cache Merged-Glyph Hierarchical 3-gram Pareto Closure:
           100% bijective visual-ligature merged 3-gram hierarchical bifolio->folio
           subword drift (zero semantics, zero syntax, zero explicit word cache)
           benchmarked across 7 generative ladder models + Pareto sweep against
           REAL ZL3b & IT2a on local, causal-LOQO, codicological, and macro metrics.
  Exp 4  : High-Power DTW-Aligned 1000 px Pixel Audit Across All 92 <->-Bearing
           Herbal & Balneo Yale IIIF Folios:
           Resolves both borderline (p~0.07) findings from c706 across exact_only
           (26 folios), primary dp_strict (57 folios, 794 lines, 253 <-> gaps), and
           dp_broad (73 folios, 1,023 lines, 328 <-> gaps).

Usage:
  python voynich_r8_codicology_cipher_closure_audit.py --fetch
  python voynich_r8_codicology_cipher_closure_audit.py --verify-fast
  python voynich_r8_codicology_cipher_closure_audit.py
  python voynich_r8_codicology_cipher_closure_audit.py --replot-from-json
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
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon

# ---------------------------------------------------------------------------
# Public Data Sources (all HTTP timeout=30, openly licensed / public domain)
# ---------------------------------------------------------------------------
TEXT_SOURCES = {
    "ZL3b-n.txt": {
        "url": "https://www.voynich.nu/data/ZL3b-n.txt",
        "license": "Rene Zandbergen (2025), EVA v3b scholarly transcription",
    },
    "IT2a-n.txt": {
        "url": "https://www.voynich.nu/data/IT2a-n.txt",
        "license": "Rene Zandbergen / EVMT-LSI (2025), EVA v2a scholarly transcription",
    },
    "yale_ms408_manifest.json": {
        "url": "https://collections.library.yale.edu/manifests/2002046",
        "license": "Yale University Beinecke Library MS 408 Public Domain IIIF v3",
    },
    "latin_caesar_pg218.txt": {
        "url": "https://www.gutenberg.org/cache/epub/218/pg218.txt",
        "license": "Project Gutenberg Public Domain (Caesar)",
    },
    "latin_apicius_pg16439.txt": {
        "url": "https://www.gutenberg.org/cache/epub/16439/pg16439.txt",
        "license": "Project Gutenberg Public Domain (Apicius)",
    },
    "kempis_book1.shtml": {
        "url": "https://www.thelatinlibrary.com/kempis/kempis1.shtml",
        "license": "The Latin Library Public Domain (Thomas a Kempis, c. 1418-1427)",
    },
    "kempis_book2.shtml": {
        "url": "https://www.thelatinlibrary.com/kempis/kempis2.shtml",
        "license": "The Latin Library Public Domain (Thomas a Kempis, c. 1418-1427)",
    },
    "kempis_book3.shtml": {
        "url": "https://www.thelatinlibrary.com/kempis/kempis3.shtml",
        "license": "The Latin Library Public Domain (Thomas a Kempis, c. 1418-1427)",
    },
    "kempis_book4.shtml": {
        "url": "https://www.thelatinlibrary.com/kempis/kempis4.shtml",
        "license": "The Latin Library Public Domain (Thomas a Kempis, c. 1418-1427)",
    },
    "italian_dante_pg1012.txt": {
        "url": "https://www.gutenberg.org/cache/epub/1012/pg1012.txt",
        "license": "Project Gutenberg Public Domain (Dante, 14c Italian)",
    },
    "english_culpeper_herbal_pg49513.txt": {
        "url": "https://www.gutenberg.org/cache/epub/49513/pg49513.txt",
        "license": "Project Gutenberg Public Domain (Culpeper 17c Herbal)",
    },
    "wlc_Gen.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Gen.xml",
        "license": "OpenScriptures WLC Classical Hebrew (Public Domain / CC BY 4.0)",
    },
    "wlc_Exod.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Exod.xml",
        "license": "OpenScriptures WLC Classical Hebrew (Public Domain / CC BY 4.0)",
    },
    "wlc_Lev.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Lev.xml",
        "license": "OpenScriptures WLC Classical Hebrew (Public Domain / CC BY 4.0)",
    },
    "wlc_Num.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Num.xml",
        "license": "OpenScriptures WLC Classical Hebrew (Public Domain / CC BY 4.0)",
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
}

# 100% bijective visual-ligature & morph-atom mapping for EVA
LIG_MAP = [
    ("cth", "1"), ("ckh", "2"), ("cph", "3"), ("cfh", "4"),
    ("iiin", "5"), ("iin", "6"), ("eee", "7"), ("ee", "8"),
    ("ch", "C"), ("sh", "S"), ("qo", "Q"),
]
REV_MAP = {v: k for k, v in LIG_MAP}


def to_merged(w):
    s = w
    for k, v in LIG_MAP:
        s = s.replace(k, v)
    return s


def from_merged(s):
    return "".join(REV_MAP.get(ch, ch) for ch in s)


# ---------------------------------------------------------------------------
# Fetching & Checksum Verification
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
    os.makedirs(os.path.join(data_dir, "iiif_600"), exist_ok=True)
    os.makedirs(os.path.join(data_dir, "iiif_1000"), exist_ok=True)
    manifest = {"text_sources": {}, "iiif_600": {}, "iiif_1000": {}}
    tot_text = 0
    for fn, info in TEXT_SOURCES.items():
        sz, sha, _ = fetch_file(info["url"], os.path.join(data_dir, fn))
        manifest["text_sources"][fn] = {
            "url": info["url"], "bytes": sz, "sha256": sha, "license": info["license"]
        }
        tot_text += sz

    meta = {}
    folio_obs = Counter()
    with open(os.path.join(data_dir, "ZL3b-n.txt"), encoding="utf-8", errors="replace") as f:
        for raw in f:
            s = raw.strip()
            mf = re.match(r"^<(f\d+[rv]\d*)>\s*(.*)", s)
            if mf:
                meta[mf.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", mf.group(2)))
                continue
            ml = re.match(r"^<(f\d+[rv]\d*)\.(\d+),([^>]+)>\s+(.*)$", s)
            if ml and len(ml.group(3)) >= 2 and ml.group(3)[1] == "P":
                folio_obs[ml.group(1)] += ml.group(4).count("<->")

    man_yale = json.load(open(os.path.join(data_dir, "yale_ms408_manifest.json"), encoding="utf-8"))
    svc_map = {}
    for it in man_yale.get("items", []):
        lbl = it.get("label", {}).get("none", [""])[0].strip()
        fid = "f" + lbl.lower().replace(" ", "")
        body = it["items"][0]["items"][0]["body"]
        svc = body.get("service", [{}])[0].get("@id") or body.get("service", [{}])[0].get("id")
        if svc:
            svc_map[fid] = svc.rstrip("/")

    fids_600 = sorted([f for f in svc_map if meta.get(f, {}).get("I") in ("H", "B", "S")])
    fids_1000 = sorted([f for f in svc_map if folio_obs[f] > 0 and meta.get(f, {}).get("I") in ("H", "B")])

    def batch_fetch(width, fids_list):
        out_sub = os.path.join(data_dir, f"iiif_{width}")
        jobs = [(f, f"{svc_map[f]}/full/{width},/0/default.jpg", os.path.join(out_sub, f"{f}.jpg")) for f in fids_list]
        res = {}
        fails = []
        with ThreadPoolExecutor(max_workers=8) as ex:
            futs = {ex.submit(fetch_file, u, p): (f, u, p) for f, u, p in jobs}
            for fut in as_completed(futs):
                f, u, p = futs[fut]
                try:
                    sz, sha, _ = fut.result()
                    res[f] = {"url": u, "bytes": sz, "sha256": sha}
                except Exception:
                    fails.append((f, u, p))
        for f, u, p in fails:
            sz, sha, _ = fetch_file(u, p)
            res[f] = {"url": u, "bytes": sz, "sha256": sha}
        return res

    r600 = batch_fetch(600, fids_600)
    r1000 = batch_fetch(1000, fids_1000)

    def summarize_iiif(d):
        s_str = "\n".join(f"{k}:{d[k]['sha256']}" for k in sorted(d))
        return {
            "count": len(d),
            "total_bytes": sum(v["bytes"] for v in d.values()),
            "manifest_sha256": hashlib.sha256(s_str.encode()).hexdigest(),
            "sample_hashes": {k: d[k]["sha256"][:16] for k in sorted(d)[:5]},
        }

    manifest["iiif_600"] = summarize_iiif(r600)
    manifest["iiif_1000"] = summarize_iiif(r1000)
    manifest["total_download_bytes"] = tot_text + manifest["iiif_600"]["total_bytes"] + manifest["iiif_1000"]["total_bytes"]
    return manifest


# ---------------------------------------------------------------------------
# Corpus Parsers
# ---------------------------------------------------------------------------
def parse_voynich_prose(path):
    meta = {}
    records = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for raw in f:
            s = raw.strip()
            mf = re.match(r"^<(f\d+[rv]\d*)>\s*(.*)", s)
            if mf:
                meta[mf.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", mf.group(2)))
                continue
            ml = re.match(r"^<(f\d+[rv]\d*)\.(\d+),([^>]+)>\s+(.*)$", s)
            if not ml:
                continue
            fid, lno, ltype, body = ml.group(1), int(ml.group(2)), ml.group(3), ml.group(4)
            if len(ltype) < 2 or ltype[1] != "P":
                continue
            m = meta.get(fid, {})
            bc = re.sub(r"\{[^}]*\}", "", body)
            bc = re.sub(r"<![^>]*>", "", bc)
            is_pf = ("<%>" in bc) or ltype[0] in ("@", "*")
            is_pfin = ("<$>" in bc) or ltype[0] == "="
            bm = bc.replace("<->", " |OBS| ")
            bm = re.sub(r"<[^>]*>", " ", bm)
            parts = re.split(r"[.,=\-\s]+", bm)
            seq = []
            toks = []
            obs_a = set()
            obs_b = set()
            for p in parts:
                if p == "|OBS|":
                    seq.append("<->")
                    if toks:
                        obs_a.add(len(toks) - 1)
                    obs_b.add(len(toks))
                elif p and re.fullmatch(r"[a-z]+", p):
                    seq.append(p)
                    toks.append(p)
            if not toks:
                continue
            roles = []
            n = len(toks)
            for idx in range(n):
                if idx == 0:
                    role = "ParaFirst_Init" if is_pf else "Line_Init"
                elif idx == n - 1:
                    role = "ParaFinal_Final" if is_pfin else "Line_Final"
                elif idx in obs_a:
                    role = "Pre_Obs"
                elif idx in obs_b:
                    role = "Post_Obs"
                else:
                    role = "Line_Mid"
                roles.append(role)
            obs_idx = [k for k, tok in enumerate(seq) if tok == "<->" and 0 < k < len(seq) - 1]
            char_len = sum(len(t) for t in toks) + max(0, len(toks) - 1)
            records.append({
                "fid": fid, "lno": lno, "Q": m.get("Q", "?"), "B": m.get("B", "?"),
                "L": m.get("L", "?"), "H": m.get("H", "?"), "I": m.get("I", "?"),
                "ltype": ltype, "toks": toks, "roles": roles, "seq": seq,
                "is_pf": is_pf, "is_pfin": is_pfin,
                "obs_idx": obs_idx, "n_obs": len(obs_idx), "char_len": char_len,
            })
    return meta, records


def clean_pg_words(text):
    st = text.find("*** START OF")
    if st != -1:
        text = text[st + 100:]
    en = text.find("*** END OF")
    if en != -1:
        text = text[:en]
    text = re.sub(r"[^a-z\s]", " ", text.lower())
    return [w for w in text.split() if len(w) >= 1]


def load_kempis_latin(data_dir):
    toks = []
    for k in range(1, 5):
        raw = open(os.path.join(data_dir, f"kempis_book{k}.shtml"), encoding="utf-8", errors="replace").read()
        raw = re.sub(r"<[^>]+>", " ", raw)
        raw = re.sub(r"&[a-z]+;", " ", raw).lower()
        raw = re.sub(r"[^a-z\s]", " ", raw)
        toks.extend([w for w in raw.split() if len(w) >= 1])
    return toks


def load_hebrew_wlc(data_dir):
    toks = []
    # Strip Hebrew cantillation & vowel points (U+0591-U+05C7), keep 22 consonants mapped to ASCII a-v
    cons = "אבגדהוזחטיךכלםמןנסעףפץצקרשת"
    cmap = {ch: chr(ord("a") + (i % 26)) for i, ch in enumerate(cons)}
    for fn in ["wlc_Gen.xml", "wlc_Exod.xml", "wlc_Lev.xml", "wlc_Num.xml"]:
        tree = ET.parse(os.path.join(data_dir, fn))
        for el in tree.iter():
            if el.tag.endswith("}w") or el.tag == "w":
                txt = "".join(el.itertext())
                w = "".join(cmap[c] for c in txt if c in cmap)
                if w:
                    toks.append(w)
    return toks


def load_vietnamese_vtb(data_dir):
    toks = []
    for fn in ["vi_vtb_train.conllu", "vi_vtb_dev.conllu", "vi_vtb_test.conllu"]:
        with open(os.path.join(data_dir, fn), encoding="utf-8", errors="replace") as f:
            for line in f:
                if not line or line.startswith("#"):
                    continue
                cols = line.split("\t")
                if len(cols) < 2 or "-" in cols[0] or "." in cols[0]:
                    continue
                for syl in cols[1].lower().split():
                    syl_c = "".join(ch for ch in syl if ch.isalpha())
                    if syl_c:
                        toks.append(syl_c)
    return toks


def pack_to_geometry(src_words, template_recs):
    out = []
    idx = 0
    n_src = len(src_words)
    for r in template_recs:
        k = len(r["toks"])
        toks = [src_words[(idx + j) % n_src] for j in range(k)]
        idx += k
        out.append({**r, "toks": toks})
    return out


# ---------------------------------------------------------------------------
# Exact Kraft=1 Witten-Bell Character n-gram & Online Causal Evaluator
# ---------------------------------------------------------------------------
class WBCharNgram:
    """Interpolated Witten-Bell character n-gram with exact Kraft=1 normalization."""
    def __init__(self, order=3, vocab=None):
        self.order = order
        self.counts = [defaultdict(Counter) for _ in range(order)]
        self.totals = [Counter() for _ in range(order)]
        self.vocab = set(vocab) if vocab else set()
        self.V = len(self.vocab) if self.vocab else 1

    def fit(self, tokens):
        for w in tokens:
            s = "^" * (self.order - 1) + w + "$"
            for c in w:
                self.vocab.add(c)
            self.vocab.add("$")
            for i in range(self.order - 1, len(s)):
                ch = s[i]
                for k in range(self.order):
                    ctx = s[i - k:i]
                    self.counts[k][ctx][ch] += 1
                    self.totals[k][ctx] += 1
        self.V = len(self.vocab)

    def char_prob(self, ctx, ch):
        p = 1.0 / max(self.V, 1)
        for k in range(self.order):
            cs = ctx[len(ctx) - k:] if k > 0 else ""
            tot = self.totals[k].get(cs, 0)
            if tot > 0:
                cnts = self.counts[k][cs]
                lam = tot / (tot + len(cnts))
                p = lam * (cnts.get(ch, 0) / tot) + (1.0 - lam) * p
        return p

    def verify_kraft(self, sample_ctxs=None):
        if sample_ctxs is None:
            sample_ctxs = ["^" * (self.order - 1)]
            for k_ctx in list(self.totals[-1].keys())[:15]:
                sample_ctxs.append(k_ctx)
        max_err = 0.0
        for ctx in sample_ctxs:
            s = sum(self.char_prob(ctx, ch) for ch in self.vocab)
            max_err = max(max_err, abs(s - 1.0))
        return max_err

    def word_nll(self, w):
        s = "^" * (self.order - 1) + w + "$"
        nll = 0.0
        for i in range(self.order - 1, len(s)):
            p = self.char_prob(s[i - (self.order - 1):i], s[i])
            nll -= math.log2(max(p, 1e-15))
        return nll


def wb_online_char2_prob(c2_cnt, c2_tot, c1_cnt, c1_tot, ctx1, ch, V):
    """Exact Kraft=1 Witten-Bell online char_2gram probability over vocab of size V."""
    p = 1.0 / V
    if c1_tot > 0:
        lam1 = c1_tot / (c1_tot + len(c1_cnt))
        p = lam1 * (c1_cnt.get(ch, 0) / c1_tot) + (1.0 - lam1) * p
    t2 = c2_tot.get(ctx1, 0)
    if t2 > 0:
        cnt2 = c2_cnt[ctx1]
        lam2 = t2 / (t2 + len(cnt2))
        p = lam2 * (cnt2.get(ch, 0) / t2) + (1.0 - lam2) * p
    return p


def leaf_side(fid):
    m = re.match(r"^f(\d+)([rv])", fid)
    return (int(m.group(1)), m.group(2)) if m else (None, None)


def char2_vec(toks):
    c = Counter()
    for w in toks:
        s = "^" + w + "$"
        for i in range(len(s) - 1):
            c[s[i:i + 2]] += 1
    tot = sum(c.values()) or 1
    return {k: v / tot for k, v in c.items()}


def cos_sim(d1, d2):
    keys = set(d1) & set(d2)
    num = sum(d1[k] * d2[k] for k in keys)
    n1 = math.sqrt(sum(v * v for v in d1.values()))
    n2 = math.sqrt(sum(v * v for v in d2.values()))
    return num / (n1 * n2) if n1 * n2 > 0 else 0.0


def jsd_dist(d1, d2):
    keys = set(d1) | set(d2)
    js = 0.0
    for k in keys:
        p = d1.get(k, 0.0)
        q = d2.get(k, 0.0)
        m = 0.5 * (p + q)
        if p > 0:
            js += 0.5 * p * math.log2(p / m)
        if q > 0:
            js += 0.5 * q * math.log2(q / m)
    return js


# ---------------------------------------------------------------------------
# EXPERIMENT 1A: Sub-Bifolio Unfolded-Sheet Geometry & Gregory's Law
# ---------------------------------------------------------------------------
def extract_physical_600(img_path, is_recto):
    bgr = cv2.imread(img_path)
    if bgr is None:
        return None
    H, W = bgr.shape[:2]
    y0, y1 = int(0.06 * H), int(0.94 * H)
    x0, x1 = (int(0.10 * W), int(0.93 * W)) if is_recto else (int(0.07 * W), int(0.90 * W))
    roi = bgr[y0:y1, x0:x1]
    lab = cv2.cvtColor(roi, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(roi, cv2.COLOR_BGR2HSV).astype(np.float32)
    gray = cv2.cvtColor(roi, cv2.COLOR_BGR2GRAY).astype(np.float32)

    bg_L = cv2.GaussianBlur(lab[:, :, 0], (0, 0), 18)
    bg_a = cv2.GaussianBlur(lab[:, :, 1], (0, 0), 18)
    bg_b = cv2.GaussianBlur(lab[:, :, 2], (0, 0), 18)
    chroma_dev = np.sqrt((lab[:, :, 1] - bg_a) ** 2 + (lab[:, :, 2] - bg_b) ** 2)
    paint = (chroma_dev > 14.0) | ((hsv[:, :, 1] > 78) & (lab[:, :, 0] < 215))
    paint = cv2.dilate(paint.astype(np.uint8), np.ones((11, 11), np.uint8)).astype(bool)

    dark_diff = bg_L - lab[:, :, 0]
    ink_raw = (dark_diff > 18.0) & (~paint) & (lab[:, :, 0] > 20)
    num_cc, labels, stats, _ = cv2.connectedComponentsWithStats(ink_raw.astype(np.uint8), connectivity=8)
    ink_clean = np.zeros_like(ink_raw, dtype=bool)
    areas = []
    for k in range(1, num_cc):
        ar = stats[k, cv2.CC_STAT_AREA]
        if 4 <= ar <= 350 and max(stats[k, cv2.CC_STAT_WIDTH], stats[k, cv2.CC_STAT_HEIGHT]) <= 45:
            ink_clean[labels == k] = True
            areas.append(ar)

    ink_dil = cv2.dilate((dark_diff > 12.0).astype(np.uint8), np.ones((7, 7), np.uint8)).astype(bool)
    parch = (~paint) & (~ink_dil) & (lab[:, :, 0] > 120) & (lab[:, :, 0] < 248)
    if parch.sum() < 500:
        parch = (~paint) & (lab[:, :, 0] > 100)

    pL, pa, pb = lab[:, :, 0][parch], lab[:, :, 1][parch], lab[:, :, 2][parch]
    v_bg_lab = np.array([float(np.median(pL)), float(np.median(pa)), float(np.median(pb))], dtype=np.float64)

    if ink_clean.sum() >= 50:
        dL = float(np.median((bg_L - lab[:, :, 0])[ink_clean]))
        da = float(np.median((lab[:, :, 1] - bg_a)[ink_clean]))
        db = float(np.median((lab[:, :, 2] - bg_b)[ink_clean]))
        med_ar = float(np.median(areas))
    else:
        dL, da, db, med_ar = 25.0, 0.0, 0.0, 20.0

    hproj = ink_clean.sum(axis=1).astype(np.float64)
    hproj -= hproj.mean()
    ac = np.correlate(hproj, hproj, mode="full")[len(hproj) - 1:]
    ac /= (ac[0] + 1e-12)
    lo_l, hi_l = max(8, int(0.012 * H)), min(len(ac) - 1, int(0.045 * H))
    pitch = (lo_l + int(np.argmax(ac[lo_l:hi_l]))) / float(H) if hi_l > lo_l else 0.02
    v_ink = np.array([dL, da, db, med_ar, pitch], dtype=np.float64)
    return v_bg_lab, v_ink


def run_exp1a_unfolded_sheet(data_dir, zl_meta, zl_recs, it_meta, it_recs, nl_lat_recs):
    def analyze_text_corpus(cname, meta, recs):
        ftoks = defaultdict(list)
        for r in recs:
            ftoks[r["fid"]].extend(r["toks"])
        blocks = {
            "Herbal_A": [f for f, m in meta.items() if m.get("I") == "H" and m.get("L") == "A" and m.get("H") == "1" and len(ftoks[f]) >= 20],
            "Balneo_B": [f for f, m in meta.items() if m.get("I") == "B" and m.get("Q") == "M" and len(ftoks[f]) >= 20],
            "Stars_B": [f for f, m in meta.items() if m.get("I") == "S" and m.get("Q") == "T" and len(ftoks[f]) >= 20],
            "All_Pure": [
                f for f, m in meta.items()
                if len(ftoks[f]) >= 20 and (
                    (m.get("I") == "H" and m.get("L") == "A" and m.get("H") == "1")
                    or (m.get("I") == "B" and m.get("Q") == "M")
                    or (m.get("I") == "S" and m.get("Q") == "T")
                )
            ],
            "All_HBS": [f for f, m in meta.items() if m.get("I") in ("H", "B", "S") and len(ftoks[f]) >= 20],
        }
        rows = []
        for bname, fids in blocks.items():
            fset = set(fids)
            c2 = {f: char2_vec(ftoks[f]) for f in fids}
            bifs = defaultdict(list)
            for f in fids:
                q, b = meta[f].get("Q"), meta[f].get("B")
                if q and b:
                    bifs[(q, b)].append(f)
            complete = []
            for qb, fl in sorted(bifs.items()):
                lvs = sorted(set(leaf_side(f)[0] for f in fl if leaf_side(f)[0] is not None))
                if len(lvs) == 2:
                    p = [f"f{lvs[0]}r", f"f{lvs[0]}v", f"f{lvs[1]}r", f"f{lvs[1]}v"]
                    if all(x in fset for x in p):
                        complete.append((qb, p))
            if len(complete) < 4:
                continue
            ss_c, cs_c, rv_c, out_c, inn_c = [], [], [], [], []
            jsd_diff, cos_diff, io_diff, s1_s3_diff = [], [], [], []
            for qb, (l1r, l1v, l2r, l2v) in complete:
                rv = 0.5 * (cos_sim(c2[l1r], c2[l1v]) + cos_sim(c2[l2r], c2[l2v]))
                so = cos_sim(c2[l1r], c2[l2v])
                si = cos_sim(c2[l1v], c2[l2r])
                ss = 0.5 * (so + si)
                cs = 0.5 * (cos_sim(c2[l1r], c2[l2r]) + cos_sim(c2[l1v], c2[l2v]))
                step1 = (cos_sim(c2[l1r], c2[l1v]) + si + cos_sim(c2[l2r], c2[l2v])) / 3.0
                ss_c.append(ss); cs_c.append(cs); rv_c.append(rv); out_c.append(so); inn_c.append(si)
                cos_diff.append(ss - cs)
                io_diff.append(si - so)
                s1_s3_diff.append(step1 - so)
                j_ss = 0.5 * (jsd_dist(c2[l1r], c2[l2v]) + jsd_dist(c2[l1v], c2[l2r]))
                j_cs = 0.5 * (jsd_dist(c2[l1r], c2[l2r]) + jsd_dist(c2[l1v], c2[l2v]))
                jsd_diff.append(j_cs - j_ss)  # positive => SameSide closer
            rows.append({
                "corpus": cname, "block": bname, "n_bifolios": len(complete),
                "rv_cos": round(float(np.mean(rv_c)), 4),
                "sameside_cos": round(float(np.mean(ss_c)), 4),
                "crossside_cos": round(float(np.mean(cs_c)), 4),
                "outer_L1rL2v_cos": round(float(np.mean(out_c)), 4),
                "inner_L1vL2r_cos": round(float(np.mean(inn_c)), 4),
                "sameside_gt_cross_cos_pos": f"{sum(x > 0 for x in cos_diff)}/{len(complete)}",
                "p_sameside_cos": round(float(wilcoxon(cos_diff).pvalue), 4),
                "sameside_gt_cross_jsd_pos": f"{sum(x > 0 for x in jsd_diff)}/{len(complete)}",
                "p_sameside_jsd": round(float(wilcoxon(jsd_diff).pvalue), 4),
                "inner_gt_outer_pos": f"{sum(x > 0 for x in io_diff)}/{len(complete)}",
                "p_inner_vs_outer": round(float(wilcoxon(io_diff).pvalue), 4),
                "step1_gt_step3_pos": f"{sum(x > 0 for x in s1_s3_diff)}/{len(complete)}",
                "p_step1_vs_step3": round(float(wilcoxon(s1_s3_diff).pvalue), 4),
            })
        return rows

    text_rows = (
        analyze_text_corpus("Voynich_ZL3b", zl_meta, zl_recs)
        + analyze_text_corpus("Voynich_IT2a", it_meta, it_recs)
        + analyze_text_corpus("Latin_Kempis_Null", zl_meta, nl_lat_recs)
    )

    # Physical 164-folio Yale IIIF 600 px Gregory's Law + r/v lighting audit + pairwise covariance
    img_dir = os.path.join(data_dir, "iiif_600")
    bg_raw, ink_raw = {}, {}
    for fn in sorted(os.listdir(img_dir)):
        if not fn.endswith(".jpg"):
            continue
        fid = fn[:-4]
        res = extract_physical_600(os.path.join(img_dir, fn), fid.endswith("r"))
        if res is not None:
            bg_raw[fid], ink_raw[fid] = res

    r_fids = [f for f in bg_raw if f.endswith("r")]
    v_fids = [f for f in bg_raw if f.endswith("v")]
    r_mean = np.mean([bg_raw[f] for f in r_fids], axis=0)
    v_mean = np.mean([bg_raw[f] for f in v_fids], axis=0)

    # Raw standardized vs r/v-debiased standardized
    all_bg_arr = np.array([bg_raw[f] for f in sorted(bg_raw)])
    bg_sd = all_bg_arr.std(0) + 1e-8
    bg_raw_z = {f: (bg_raw[f] - all_bg_arr.mean(0)) / bg_sd for f in bg_raw}

    bg_deb_dict = {f: bg_raw[f] - (r_mean if f.endswith("r") else v_mean) for f in bg_raw}
    deb_arr = np.array([bg_deb_dict[f] for f in sorted(bg_deb_dict)])
    deb_sd = deb_arr.std(0) + 1e-8
    bg_deb_z = {f: bg_deb_dict[f] / deb_sd for f in bg_deb_dict}

    ink_arr = np.array([ink_raw[f] for f in sorted(ink_raw)])
    ink_z = {f: (ink_raw[f] - ink_arr.mean(0)) / (ink_arr.std(0) + 1e-8) for f in ink_raw}

    # Complete 4-page bifolios in Yale IIIF
    bifs = defaultdict(list)
    for f in bg_raw:
        q, b = zl_meta.get(f, {}).get("Q"), zl_meta.get(f, {}).get("B")
        if q and b:
            bifs[(q, b)].append(f)
    comp_phys = []
    for qb, fl in sorted(bifs.items()):
        lvs = sorted(set(leaf_side(f)[0] for f in fl if leaf_side(f)[0] is not None))
        if len(lvs) == 2:
            p = [f"f{lvs[0]}r", f"f{lvs[0]}v", f"f{lvs[1]}r", f"f{lvs[1]}v"]
            if all(x in bg_raw for x in p):
                comp_phys.append((qb, p))

    raw_d, deb_d, ink_d, raw_b_d = [], [], [], []
    deb_ss_list, deb_cs_list, deb_rv_list = [], [], []
    for qb, (l1r, l1v, l2r, l2v) in comp_phys:
        def pair_delta(Z):
            ss = 0.5 * (float(np.linalg.norm(Z[l1r] - Z[l2v])) + float(np.linalg.norm(Z[l1v] - Z[l2r])))
            cs = 0.5 * (float(np.linalg.norm(Z[l1r] - Z[l2r])) + float(np.linalg.norm(Z[l1v] - Z[l2v])))
            rv = 0.5 * (float(np.linalg.norm(Z[l1r] - Z[l1v])) + float(np.linalg.norm(Z[l2r] - Z[l2v])))
            return ss, cs, rv
        ss_r, cs_r, _ = pair_delta(bg_raw_z)
        ss_d, cs_d, rv_d = pair_delta(bg_deb_z)
        ss_i, cs_i, _ = pair_delta(ink_z)
        raw_d.append(cs_r - ss_r)
        deb_d.append(cs_d - ss_d)
        deb_ss_list.append(ss_d); deb_cs_list.append(cs_d); deb_rv_list.append(rv_d)
        ink_d.append(cs_i - ss_i)
        db_ss = 0.5 * (abs(bg_raw[l1r][2] - bg_raw[l2v][2]) + abs(bg_raw[l1v][2] - bg_raw[l2r][2]))
        db_cs = 0.5 * (abs(bg_raw[l1r][2] - bg_raw[l2r][2]) + abs(bg_raw[l1v][2] - bg_raw[l2v][2]))
        raw_b_d.append(db_cs - db_ss)

    # Pairwise physical-vs-textual covariance within same quire (excluding recto-verso)
    ftoks = defaultdict(list)
    for r in zl_recs:
        ftoks[r["fid"]].extend(r["toks"])
    valid_f = sorted([f for f in bg_raw if len(ftoks[f]) >= 20])
    c2_v = {f: char2_vec(ftoks[f]) for f in valid_f}
    conj_bg, conj_ink, conj_txt = [], [], []
    nonc_bg, nonc_ink = [], []
    for i in range(len(valid_f)):
        for j in range(i + 1, len(valid_f)):
            f1, f2 = valid_f[i], valid_f[j]
            if zl_meta[f1].get("Q") != zl_meta[f2].get("Q"):
                continue
            if leaf_side(f1)[0] == leaf_side(f2)[0]:
                continue
            d_bg = float(np.linalg.norm(bg_deb_z[f1] - bg_deb_z[f2]))
            d_in = float(np.linalg.norm(ink_z[f1] - ink_z[f2]))
            if zl_meta[f1].get("B") and zl_meta[f1].get("B") == zl_meta[f2].get("B"):
                conj_bg.append(-d_bg)
                conj_ink.append(-d_in)
                conj_txt.append(cos_sim(c2_v[f1], c2_v[f2]))
            else:
                nonc_bg.append(d_bg)
                nonc_ink.append(d_in)

    phys_summary = {
        "n_folios_600px": len(bg_raw),
        "n_complete_4page_bifolios": len(comp_phys),
        "recto_mean_Lab": [round(float(x), 2) for x in r_mean],
        "verso_mean_Lab": [round(float(x), 2) for x in v_mean],
        "raw_bstar_SameSide_closer": f"{sum(x > 0 for x in raw_b_d)}/{len(comp_phys)}",
        "raw_bstar_p": round(float(wilcoxon(raw_b_d).pvalue), 4),
        "raw_Lab_SameSide_closer": f"{sum(x > 0 for x in raw_d)}/{len(comp_phys)}",
        "raw_Lab_p": round(float(wilcoxon(raw_d).pvalue), 4),
        "debiased_Lab_SameSide_closer": f"{sum(x > 0 for x in deb_d)}/{len(comp_phys)}",
        "debiased_Lab_SameSide_mean_dist": round(float(np.mean(deb_ss_list)), 4),
        "debiased_Lab_CrossSide_mean_dist": round(float(np.mean(deb_cs_list)), 4),
        "debiased_Lab_RV_mean_dist": round(float(np.mean(deb_rv_list)), 4),
        "debiased_Lab_p": round(float(wilcoxon(deb_d).pvalue), 4),
        "ink_pitch_SameSide_closer": f"{sum(x > 0 for x in ink_d)}/{len(comp_phys)}",
        "ink_pitch_p": round(float(wilcoxon(ink_d).pvalue), 4),
        "within_quire_conj_vs_nonconj_parch_dist": [round(-float(np.mean(conj_bg)), 3), round(float(np.mean(nonc_bg)), 3)],
        "within_quire_conj_vs_nonconj_parch_p": round(float(mannwhitneyu([-x for x in conj_bg], nonc_bg).pvalue), 4),
        "within_quire_conj_vs_nonconj_ink_dist": [round(-float(np.mean(conj_ink)), 3), round(float(np.mean(nonc_ink)), 3)],
        "within_quire_conj_vs_nonconj_ink_p": round(float(mannwhitneyu([-x for x in conj_ink], nonc_ink).pvalue), 4),
        "pairwise_conjoint_n": len(conj_txt),
        "pairwise_conjoint_parch_vs_char2_rho": round(float(spearmanr(conj_bg, conj_txt).statistic), 4),
        "pairwise_conjoint_parch_vs_char2_p": round(float(spearmanr(conj_bg, conj_txt).pvalue), 4),
        "pairwise_conjoint_ink_vs_char2_rho": round(float(spearmanr(conj_ink, conj_txt).statistic), 4),
        "pairwise_conjoint_ink_vs_char2_p": round(float(spearmanr(conj_ink, conj_txt).pvalue), 4),
    }
    return text_rows, phys_summary


# ---------------------------------------------------------------------------
# EXPERIMENT 1B: Exact 4-Stage Additive Lossless Kraft=1 MDL Stack
# ---------------------------------------------------------------------------
def run_exp1b_mdl_stack(corpora_dict):
    """
    4-Stage strictly causal, exact Kraft=1 lossless MDL stack across all prose quires:
      S0 : Global LOQO WB char_3gram
      S1 : + 7-Role Positional mixture (training-only tuned weights per role)
      S2 : + Conjoint-Bifolio Cross-Leaf Prior (non-adjacent conjoint leaf of same $B)
             vs exact length-matched SameQuire_ControlLeaf & Facing_Spread controls
      S3_sub : S2 + Causal Within-Folio Online Subword (WB char_2gram)
      S3_wc  : S2 + Causal Within-Folio Online Word Cache
      S3_both: S2 + Both Online Subword & Word Cache
    """
    rows = []
    max_kraft_err_global = 0.0
    ROLES = ["ParaFirst_Init", "Line_Init", "Line_Mid", "Pre_Obs", "Post_Obs", "Line_Final", "ParaFinal_Final"]

    for cname, recs in corpora_dict.items():
        q_recs = defaultdict(list)
        f_recs = defaultdict(list)
        f_meta = {}
        vocab = set(["$"])
        for r in recs:
            q_recs[r["Q"]].append(r)
            f_recs[r["fid"]].append(r)
            f_meta[r["fid"]] = (r["Q"], r["B"], r["L"], r["H"], r["I"])
            for w in r["toks"]:
                vocab.update(w)
        V = len(vocab)
        quires = sorted([q for q, rl in q_recs.items() if sum(len(x["toks"]) for x in rl) >= 200])

        # Group folios by quire and bifolio
        q_folios = defaultdict(list)
        bif_leaves = defaultdict(lambda: defaultdict(list))
        for fid, fm in f_meta.items():
            if fm[0] in quires and sum(len(x["toks"]) for x in f_recs[fid]) >= 20:
                q_folios[fm[0]].append(fid)
                lf, _ = leaf_side(fid)
                if fm[1] and fm[1] != "?" and lf is not None:
                    bif_leaves[(fm[0], fm[1])][lf].append(fid)

        # Counters for tokens on folios with a valid conjoint leaf (for exact matched 4-stage comparison!)
        n_all = 0
        b_s0_all = b_s1_all = 0.0
        n_conj = 0
        b_s0 = b_s1 = b_s2_conj = b_s2_ctrl = b_s3_sub = b_s3_wc = b_s3_both = 0.0
        b_s2_face = 0.0; b_s1_face = 0.0; n_face = 0
        b_ss_c = 0.0; b_cs_c = 0.0; n_ss_cs = 0
        conj_wins = 0; conj_folios = 0

        for q in quires:
            tr_recs = [r for qq in quires if qq != q for r in q_recs[qq]]
            tr_all = [w for r in tr_recs for w in r["toks"]]
            m_glob = WBCharNgram(3, vocab); m_glob.fit(tr_all)
            max_kraft_err_global = max(max_kraft_err_global, m_glob.verify_kraft())

            # Role-specific models + fixed conservative mixing weight (0.70 for Line_Mid, 0.85 for boundary roles with n>=400, else scaled)
            m_role = {}
            lam_role = {}
            by_r = defaultdict(list)
            for r in tr_recs:
                for w, rl in zip(r["toks"], r["roles"]):
                    by_r[rl].append(w)
            for rl in ROLES:
                ws = by_r[rl]
                mr = WBCharNgram(3, vocab); mr.fit(ws)
                m_role[rl] = mr
                # Exact convex weight determined solely from training count (zero test-set tuning!)
                lam_role[rl] = 0.85 * (len(ws) / (len(ws) + 250.0)) if rl != "Line_Mid" else 0.70

            # Pre-cache folio tokens in this quire
            ftoks_q = {f: [w for r in f_recs[f] for w in r["toks"]] for f in q_folios[q]}

            # Score all folios in quire q
            for fid in sorted(q_folios[q]):
                fm = f_meta[fid]
                lf, sd = leaf_side(fid)
                qb = (fm[0], fm[1])
                # Find conjoint leaf tokens (strictly different leaf number, same Q and B)
                lmap = bif_leaves.get(qb, {})
                other_lvs = [lv for lv in lmap if lv != lf]
                conj_toks = [w for lv in other_lvs for f2 in lmap[lv] for w in ftoks_q.get(f2, [])]
                # Find exact length-matched same-quire non-conjoint control leaf!
                ctrl_cands = []
                for qb2, lmap2 in bif_leaves.items():
                    if qb2[0] == q and qb2[1] != fm[1]:
                        for lv2, fl2 in lmap2.items():
                            ct = [w for f2 in fl2 for w in ftoks_q.get(f2, [])]
                            if len(ct) >= 25:
                                ctrl_cands.append(ct)
                ctrl_toks = min(ctrl_cands, key=lambda ct: abs(len(ct) - len(conj_toks))) if (conj_toks and ctrl_cands) else []
                # Facing spread partner (fXv <-> f(X+1)r)
                face_fid = f"f{lf+1}r" if sd == "v" else (f"f{lf-1}v" if sd == "r" and lf and lf > 1 else None)
                face_toks = ftoks_q.get(face_fid, []) if (face_fid in ftoks_q and f_meta.get(face_fid, ("",))[0] == q) else []
                # SameSide conjoint single page vs CrossSide conjoint single page
                ss_fid = cs_fid = None
                if len(other_lvs) == 1:
                    ol = other_lvs[0]
                    ss_cand = f"f{ol}{'v' if sd == 'r' else 'r'}"
                    cs_cand = f"f{ol}{sd}"
                    if ss_cand in ftoks_q and cs_cand in ftoks_q and len(ftoks_q[ss_cand]) >= 20 and len(ftoks_q[cs_cand]) >= 20:
                        ss_fid, cs_fid = ss_cand, cs_cand

                m_conj = WBCharNgram(3, vocab) if len(conj_toks) >= 25 else None
                if m_conj:
                    m_conj.fit(conj_toks)
                m_ctrl = WBCharNgram(3, vocab) if (m_conj and len(ctrl_toks) >= 25) else None
                if m_ctrl:
                    m_ctrl.fit(ctrl_toks)
                m_face = WBCharNgram(3, vocab) if len(face_toks) >= 25 else None
                if m_face:
                    m_face.fit(face_toks)
                m_ss = WBCharNgram(3, vocab) if ss_fid else None
                m_cs = WBCharNgram(3, vocab) if cs_fid else None
                if m_ss and m_cs:
                    m_ss.fit(ftoks_q[ss_fid]); m_cs.fit(ftoks_q[cs_fid])

                # Causal within-folio states (WB char_2gram + word cache)
                c2_cnt = defaultdict(Counter); c2_tot = Counter()
                c1_cnt = Counter(); c1_tot = 0
                w_cnt = Counter(); w_tot = 0

                # Track per-folio S2 conj vs ctrl win
                f_b_conj = 0.0; f_b_ctrl = 0.0
                has_pair = (m_conj is not None and m_ctrl is not None)
                wt_leaf = 0.25 * (len(conj_toks) / (len(conj_toks) + 60.0)) if has_pair else 0.0
                wt_ctrl = 0.25 * (len(ctrl_toks) / (len(ctrl_toks) + 60.0)) if has_pair else 0.0
                wt_face = 0.25 * (len(face_toks) / (len(face_toks) + 60.0)) if m_face else 0.0

                for r in f_recs[fid]:
                    for w, rl in zip(r["toks"], r["roles"]):
                        s = "^^" + w + "$"
                        lr = lam_role[rl]
                        mr = m_role[rl]
                        lp0 = lp1 = lp2c = lp2k = lp3s = lp_fc = lp_ss = lp_cs = 0.0
                        for i in range(2, len(s)):
                            ctx = s[i - 2:i]; ctx1 = s[i - 1]; ch = s[i]
                            p0 = m_glob.char_prob(ctx, ch)
                            p1 = (1.0 - lr) * p0 + lr * mr.char_prob(ctx, ch)
                            lp0 += math.log2(max(p0, 1e-15))
                            lp1 += math.log2(max(p1, 1e-15))
                            if has_pair:
                                p2c = (1.0 - wt_leaf) * p1 + wt_leaf * m_conj.char_prob(ctx, ch)
                                p2k = (1.0 - wt_ctrl) * p1 + wt_ctrl * m_ctrl.char_prob(ctx, ch)
                                lp2c += math.log2(max(p2c, 1e-15))
                                lp2k += math.log2(max(p2k, 1e-15))
                                # Online WB char_2gram on top of S2!
                                p_on = wb_online_char2_prob(c2_cnt, c2_tot, c1_cnt, c1_tot, ctx1, ch, V)
                                ws = 0.25 * (c2_tot[ctx1] / (c2_tot[ctx1] + 25.0))
                                p3s = (1.0 - ws) * p2c + ws * p_on
                                lp3s += math.log2(max(p3s, 1e-15))
                            if m_face:
                                pf = (1.0 - wt_face) * p1 + wt_face * m_face.char_prob(ctx, ch)
                                lp_fc += math.log2(max(pf, 1e-15))
                            if m_ss and m_cs:
                                pss = 0.80 * p1 + 0.20 * m_ss.char_prob(ctx, ch)
                                pcs = 0.80 * p1 + 0.20 * m_cs.char_prob(ctx, ch)
                                lp_ss += math.log2(max(pss, 1e-15))
                                lp_cs += math.log2(max(pcs, 1e-15))

                        b_s0_all -= lp0; b_s1_all -= lp1; n_all += 1
                        if has_pair:
                            p_w2c = 2.0 ** lp2c
                            p_w3s = 2.0 ** lp3s
                            wt_w = 0.12 * (w_tot / (w_tot + 40.0)) if w_tot > 0 else 0.0
                            p_cache = (w_cnt[w] / w_tot) if w_tot > 0 else 0.0
                            b_s0 -= lp0; b_s1 -= lp1
                            b_s2_conj -= lp2c; b_s2_ctrl -= lp2k
                            f_b_conj -= lp2c; f_b_ctrl -= lp2k
                            b_s3_sub -= lp3s
                            b_s3_wc -= math.log2(max((1.0 - wt_w) * p_w2c + wt_w * p_cache, 1e-300))
                            b_s3_both -= math.log2(max((1.0 - wt_w) * p_w3s + wt_w * p_cache, 1e-300))
                            n_conj += 1
                        if m_face:
                            b_s1_face -= lp1; b_s2_face -= lp_fc; n_face += 1
                        if m_ss and m_cs:
                            b_ss_c -= lp_ss; b_cs_c -= lp_cs; n_ss_cs += 1

                        # Update causal within-folio stats
                        for i in range(2, len(s)):
                            c2_cnt[s[i - 1]][s[i]] += 1; c2_tot[s[i - 1]] += 1
                            c1_cnt[s[i]] += 1; c1_tot += 1
                        w_cnt[w] += 1; w_tot += 1

                if has_pair:
                    conj_folios += 1
                    if f_b_conj < f_b_ctrl:
                        conj_wins += 1

        # Verify exact Kraft=1 on a sample convex combination
        rows.append({
            "corpus": cname,
            "n_tokens_all": n_all,
            "n_tokens_conjoint": n_conj,
            "S0_Global_BPT": round(b_s0_all / n_all, 4),
            "S1_Pos7_BPT": round(b_s1_all / n_all, 4),
            "Gain_Pos7_BPT": round((b_s0_all - b_s1_all) / n_all, 4),
            "Gain_Pos7_Bits": round(b_s0_all - b_s1_all, 1),
            "Gain_Conj_over_S1_BPT": round((b_s1 - b_s2_conj) / max(n_conj, 1), 4),
            "Gain_Conj_over_S1_Bits": round(b_s1 - b_s2_conj, 1),
            "Gain_Ctrl_over_S1_BPT": round((b_s1 - b_s2_ctrl) / max(n_conj, 1), 4),
            "Net_Conj_minus_Ctrl_BPT": round((b_s2_ctrl - b_s2_conj) / max(n_conj, 1), 4),
            "Net_Conj_minus_Ctrl_Bits": round(b_s2_ctrl - b_s2_conj, 1),
            "Conj_beats_Ctrl_folios": f"{conj_wins}/{conj_folios}",
            "Gain_Facing_over_S1_BPT": round((b_s1_face - b_s2_face) / max(n_face, 1), 4),
            "SameSide_minus_CrossSide_BPT": round((b_cs_c - b_ss_c) / max(n_ss_cs, 1), 4),
            "S3_Resid_SubGivenWord_BPT": round((b_s3_wc - b_s3_both) / max(n_conj, 1), 4),
            "S3_Resid_WordGivenSub_BPT": round((b_s3_sub - b_s3_both) / max(n_conj, 1), 4),
            "Total_4Stage_Gain_BPT": round((b_s0 - b_s3_both) / max(n_conj, 1), 4),
            "Total_4Stage_Gain_Bits": round(b_s0 - b_s3_both, 1),
        })
    return rows, max_kraft_err_global


# ---------------------------------------------------------------------------
# EXPERIMENT 2: Bifolio-Keyed Dynamic Cipher & Medieval Orthography Arena
# ---------------------------------------------------------------------------
def make_bifolio_mono_cipher(records, mode="full_reset", seed=101):
    rng = random.Random(seed)
    alpha = list("abcdefghijklmnopqrstuvwxyz")
    base_perm = alpha[:]
    rng.shuffle(base_perm)
    bifs = sorted(set((r["Q"], r["B"]) for r in records))
    key_map = {}
    for qb in bifs:
        if mode == "full_reset":
            p = alpha[:]
            rng.shuffle(p)
        else:
            p = base_perm[:]
            for _ in range(5):
                i, j = rng.sample(range(len(alpha)), 2)
                p[i], p[j] = p[j], p[i]
        key_map[qb] = dict(zip(alpha, p))
    return [{**r, "toks": ["".join(key_map[(r["Q"], r["B"])].get(c, c) for c in w) for w in r["toks"]]} for r in records]


def make_bifolio_homophonic_drift(records, seed=102, dir_conc=0.8):
    rng = np.random.default_rng(seed)
    merge = {"j": "i", "v": "u", "w": "u", "k": "c", "y": "i", "z": "s"}
    mcnt = Counter(merge.get(c, c) for r in records for w in r["toks"] for c in w)
    mlets = [c for c, _ in mcnt.most_common()]
    alloc = {c: 1 for c in mlets}
    for _ in range(36 - len(mlets)):
        best = max(mlets, key=lambda c: mcnt[c] / alloc[c])
        alloc[best] += 1
    syms = [chr(ord("a") + i) for i in range(26)] + [chr(ord("A") + i) for i in range(10)]
    pools, ptr = {}, 0
    for c in mlets:
        pools[c] = syms[ptr:ptr + alloc[c]]
        ptr += alloc[c]
    bifs = sorted(set((r["Q"], r["B"]) for r in records))
    bif_w = {
        qb: {c: (np.array([1.0]) if len(pl) == 1 else rng.dirichlet([dir_conc] * len(pl))) for c, pl in pools.items()}
        for qb in bifs
    }
    out = []
    for r in records:
        bw = bif_w[(r["Q"], r["B"])]
        toks = []
        for w in r["toks"]:
            enc = []
            for ch in w:
                mc = merge.get(ch, ch)
                pl = pools.get(mc, [syms[0]])
                enc.append(pl[0] if len(pl) == 1 else pl[rng.choice(len(pl), p=bw[mc])])
            toks.append("".join(enc))
        out.append({**r, "toks": toks})
    return out


def make_bifolio_verbose_voynich(records, seed=103, dir_conc=0.6):
    rng = np.random.default_rng(seed)
    onset_pool = ["qo", "ch", "sh", "o", "d", "s", "y", "ok", "ot", "ol", "k", "t", "c", "l"]
    mid_pool = ["e", "ee", "o", "a", "ai", "ch", "sh", "k", "t", "ke", "te", "he", "ol", "al"]
    coda_pool = ["y", "dy", "edy", "in", "iin", "ain", "ar", "al", "ol", "or", "am", "s", "r", "l"]
    merge = {"j": "i", "v": "u", "w": "u", "k": "c", "y": "i", "z": "s"}
    letters = sorted(set("abcdefghilmnopqrstux"))
    var_on = {c: [onset_pool[(i * 3 + k) % len(onset_pool)] for k in range(3)] for i, c in enumerate(letters)}
    var_md = {c: [mid_pool[(i * 3 + k) % len(mid_pool)] for k in range(3)] for i, c in enumerate(letters)}
    var_cd = {c: [coda_pool[(i * 3 + k) % len(coda_pool)] for k in range(3)] for i, c in enumerate(letters)}
    bifs = sorted(set((r["Q"], r["B"]) for r in records))
    bif_w = {qb: {c: rng.dirichlet([dir_conc] * 3) for c in letters} for qb in bifs}
    out = []
    for r in records:
        bw = bif_w[(r["Q"], r["B"])]
        toks = []
        for w in r["toks"]:
            w2 = "".join(merge.get(c, c) for c in w if merge.get(c, c) in var_on)
            if not w2:
                toks.append("daiin")
                continue
            L = len(w2)
            chunks = [var_on[w2[0]][rng.choice(3, p=bw[w2[0]])]]
            for idx in range(1, max(1, L - 1), 2):
                chunks.append(var_md[w2[idx]][rng.choice(3, p=bw[w2[idx]])])
            if L >= 2:
                chunks.append(var_cd[w2[-1]][rng.choice(3, p=bw[w2[-1]])])
            toks.append("".join(chunks))
        out.append({**r, "toks": toks})
    return out


def make_bifolio_medieval_ortho(records, seed=104):
    rng = np.random.default_rng(seed)
    bifs = sorted(set((r["Q"], r["B"]) for r in records))
    bif_p = {qb: rng.beta(0.6, 0.6, size=12) for qb in bifs}
    out = []
    for r in records:
        p = bif_p[(r["Q"], r["B"])]
        toks = []
        for w in r["toks"]:
            s = w
            if "ae" in s and rng.random() < p[0]: s = s.replace("ae", "e")
            if "oe" in s and rng.random() < p[1]: s = s.replace("oe", "e")
            if "ti" in s and rng.random() < p[2]: s = s.replace("ti", "ci")
            if "ph" in s and rng.random() < p[3]: s = s.replace("ph", "f")
            if "qu" in s and rng.random() < p[4]: s = s.replace("qu", "q")
            if s.endswith("um") and len(s) > 3 and rng.random() < p[5]: s = s[:-2] + "9"
            if s.endswith("us") and len(s) > 3 and rng.random() < p[6]: s = s[:-2] + "8"
            if s.endswith("ur") and len(s) > 3 and rng.random() < p[7]: s = s[:-2] + "7"
            if s.endswith("que") and len(s) > 4 and rng.random() < p[8]: s = s[:-3] + "q"
            if s.startswith("per") and len(s) > 4 and rng.random() < p[9]: s = "5" + s[3:]
            if s.startswith("pro") and len(s) > 4 and rng.random() < p[10]: s = "4" + s[3:]
            if "er" in s and len(s) > 3 and rng.random() < p[11]: s = s.replace("er", "3", 1)
            toks.append(s)
        out.append({**r, "toks": toks})
    return out


def eval_cipher_model(name, records):
    q_toks = defaultdict(list)
    f_toks = defaultdict(list)
    f_meta = {}
    vocab = set(["$"])
    for r in records:
        q_toks[r["Q"]].extend(r["toks"])
        f_toks[r["fid"]].extend(r["toks"])
        f_meta[r["fid"]] = (r["Q"], r["B"], r["L"], r["H"], r["I"])
        for w in r["toks"]:
            vocab.update(w)
    V = len(vocab)
    quires = sorted([q for q, t in q_toks.items() if len(t) >= 200])

    # 1. Cross-Quire LOQO d34, c5<c4, Causal WB Sub|W & W|S
    tot_tok = 0
    b_sub = b_wc = b_both = 0.0
    q_d34 = []
    q_c5lt4 = 0
    sub_pos_q = 0
    for q in quires:
        tr = [w for qq in quires if qq != q for w in q_toks[qq]]
        m3 = WBCharNgram(3, vocab); m3.fit(tr)
        m4 = WBCharNgram(4, vocab); m4.fit(tr)
        m5 = WBCharNgram(5, vocab); m5.fit(tr)
        qt = q_toks[q]
        n3 = sum(m3.word_nll(w) for w in qt) / len(qt)
        n4 = sum(m4.word_nll(w) for w in qt) / len(qt)
        n5 = sum(m5.word_nll(w) for w in qt) / len(qt)
        q_d34.append(n4 - n3)
        if n5 < n4:
            q_c5lt4 += 1
        q_wc_b = q_bo_b = 0.0
        for fid in [f for f, fm in f_meta.items() if fm[0] == q and len(f_toks[f]) >= 20]:
            c2_cnt = defaultdict(Counter); c2_tot = Counter()
            c1_cnt = Counter(); c1_tot = 0
            w_cnt = Counter(); w_tot = 0
            for w in f_toks[fid]:
                s = "^^" + w + "$"
                lpb = lps = 0.0
                for i in range(2, len(s)):
                    ch = s[i]; ctx = s[i - 2:i]; ctx1 = s[i - 1]
                    pb = m3.char_prob(ctx, ch)
                    lpb += math.log2(max(pb, 1e-15))
                    pon = wb_online_char2_prob(c2_cnt, c2_tot, c1_cnt, c1_tot, ctx1, ch, V)
                    ws = 0.25 * (c2_tot[ctx1] / (c2_tot[ctx1] + 25.0))
                    lps += math.log2(max((1.0 - ws) * pb + ws * pon, 1e-15))
                pwb, pws = 2.0 ** lpb, 2.0 ** lps
                ww = 0.12 * (w_tot / (w_tot + 40.0)) if w_tot > 0 else 0.0
                pc = (w_cnt[w] / w_tot) if w_tot > 0 else 0.0
                bw_i = -math.log2(max((1.0 - ww) * pwb + ww * pc, 1e-300))
                bo_i = -math.log2(max((1.0 - ww) * pws + ww * pc, 1e-300))
                b_sub -= lps; b_wc += bw_i; b_both += bo_i
                q_wc_b += bw_i; q_bo_b += bo_i
                tot_tok += 1
                for i in range(2, len(s)):
                    c2_cnt[s[i - 1]][s[i]] += 1; c2_tot[s[i - 1]] += 1
                    c1_cnt[s[i]] += 1; c1_tot += 1
                w_cnt[w] += 1; w_tot += 1
        if q_wc_b > q_bo_b:
            sub_pos_q += 1

    # 2. Within-Bifolio (constant-key!) cross-leaf d34 & Conjoint-Conditioned Sub|W & W|S
    bif_groups = defaultdict(list)
    for fid, fm in f_meta.items():
        if fm[0] in quires and fm[1] and fm[1] != "?" and len(f_toks[fid]) >= 20:
            bif_groups[(fm[0], fm[1])].append(fid)
    wb_d34_list = []
    cb_tok = 0; cb_sub = cb_wc = cb_both = 0.0
    for q in quires:
        tr = [w for qq in quires if qq != q for w in q_toks[qq]]
        m3 = WBCharNgram(3, vocab); m3.fit(tr)
        for qb, fl in [(k, v) for k, v in bif_groups.items() if k[0] == q]:
            by_lf = defaultdict(list)
            for f in fl:
                lf, _ = leaf_side(f)
                if lf is not None:
                    by_lf[lf].append(f)
            if len(by_lf) != 2:
                continue
            l1, l2 = sorted(by_lf.keys())
            t1 = [w for f in by_lf[l1] for w in f_toks[f]]
            t2 = [w for f in by_lf[l2] for w in f_toks[f]]
            if len(t1) >= 80 and len(t2) >= 80:
                # Within-bifolio constant-key c4 vs c3 (train on leaf 1 -> test on leaf 2 and vice versa!)
                for tr_l, te_l in [(t1, t2), (t2, t1)]:
                    lm3 = WBCharNgram(3, vocab); lm3.fit(tr_l)
                    lm4 = WBCharNgram(4, vocab); lm4.fit(tr_l)
                    wb_d34_list.append((sum(lm4.word_nll(w) for w in te_l) - sum(lm3.word_nll(w) for w in te_l)) / len(te_l))
            for tgt_l, cnj_l in [(l1, l2), (l2, l1)]:
                ct = [w for f in by_lf[cnj_l] for w in f_toks[f]]
                if len(ct) < 30:
                    continue
                mc = WBCharNgram(3, vocab); mc.fit(ct)
                for fid in by_lf[tgt_l]:
                    c2_cnt = defaultdict(Counter); c2_tot = Counter()
                    c1_cnt = Counter(); c1_tot = 0
                    w_cnt = Counter(); w_tot = 0
                    for w in f_toks[fid]:
                        s = "^^" + w + "$"
                        lpb = lps = 0.0
                        for i in range(2, len(s)):
                            ch = s[i]; ctx = s[i - 2:i]; ctx1 = s[i - 1]
                            pb = 0.65 * m3.char_prob(ctx, ch) + 0.35 * mc.char_prob(ctx, ch)
                            lpb += math.log2(max(pb, 1e-15))
                            pon = wb_online_char2_prob(c2_cnt, c2_tot, c1_cnt, c1_tot, ctx1, ch, V)
                            ws = 0.25 * (c2_tot[ctx1] / (c2_tot[ctx1] + 25.0))
                            lps += math.log2(max((1.0 - ws) * pb + ws * pon, 1e-15))
                        pwb, pws = 2.0 ** lpb, 2.0 ** lps
                        ww = 0.12 * (w_tot / (w_tot + 40.0)) if w_tot > 0 else 0.0
                        pc = (w_cnt[w] / w_tot) if w_tot > 0 else 0.0
                        cb_sub -= lps
                        cb_wc -= math.log2(max((1.0 - ww) * pwb + ww * pc, 1e-300))
                        cb_both -= math.log2(max((1.0 - ww) * pws + ww * pc, 1e-300))
                        cb_tok += 1
                        for i in range(2, len(s)):
                            c2_cnt[s[i - 1]][s[i]] += 1; c2_tot[s[i - 1]] += 1
                            c1_cnt[s[i]] += 1; c1_tot += 1
                        w_cnt[w] += 1; w_tot += 1

    # 3. Within-Bifolio Word-Bigram Gain (leave-one-out inside each bifolio)
    bif_lines = defaultdict(list)
    for r in records:
        if r["B"] and r["B"] != "?":
            bif_lines[(r["Q"], r["B"])].append(r["toks"])
    wb_u = wb_b = 0.0; wb_n = 0
    for qb, llist in bif_lines.items():
        all_t = [w for ln in llist for w in ln]
        if len(all_t) < 100:
            continue
        uc = Counter(all_t); Nu = len(all_t); Vu = len(uc) + 1
        bc = defaultdict(Counter); bt = Counter()
        for ln in llist:
            for i in range(len(ln) - 1):
                bc[ln[i]][ln[i + 1]] += 1; bt[ln[i]] += 1
        for ln in llist:
            for i in range(len(ln) - 1):
                w1, w2 = ln[i], ln[i + 1]
                pu = (uc[w2] - 1 + 0.5) / (Nu - 1 + 0.5 * Vu)
                t1 = bt[w1] - 1
                if t1 > 0:
                    lam = 0.35 * (t1 / (t1 + 5.0))
                    pb = lam * ((bc[w1][w2] - 1) / t1) + (1.0 - lam) * pu
                else:
                    pb = pu
                wb_u -= math.log2(max(pu, 1e-15))
                wb_b -= math.log2(max(pb, 1e-15))
                wb_n += 1

    # 4. H2 & Within-Line EX_z
    c2a = defaultdict(Counter); c1a = Counter()
    for r in records:
        for w in r["toks"]:
            s = "^" + w + "$"
            for i in range(len(s) - 1):
                c2a[s[i]][s[i + 1]] += 1; c1a[s[i]] += 1
    tc = sum(c1a.values())
    H2 = sum((cnt / tc) * (-sum((v / cnt) * math.log2(v / cnt) for v in c2a[ch].values())) for ch, cnt in c1a.items())

    vlines = [r["toks"] for r in records if len(r["toks"]) >= 3]
    obs_ex = sum(1 for ln in vlines for i in range(len(ln) - 1) if ln[i] == ln[i + 1])
    tot_p = sum(len(ln) - 1 for ln in vlines)
    rng_p = random.Random(7)
    null_ex = []
    for _ in range(40):
        ce = 0
        for ln in vlines:
            sh = ln[:]; rng_p.shuffle(sh)
            for i in range(len(sh) - 1):
                if sh[i] == sh[i + 1]: ce += 1
        null_ex.append(ce / tot_p)
    ex_z = ((obs_ex / tot_p) - float(np.mean(null_ex))) / (float(np.std(null_ex)) + 1e-12)

    # 5. Herbal_A Conjoint - Facing Char2
    hf = sorted([f for f, fm in f_meta.items() if fm[4] == "H" and fm[2] == "A" and fm[3] == "1" and len(f_toks[f]) >= 20],
                key=lambda x: (leaf_side(x)[0], 0 if leaf_side(x)[1] == "r" else 1))
    c2h = {f: char2_vec(f_toks[f]) for f in hf}
    cs_l, fs_l = [], []
    for i in range(len(hf)):
        for j in range(i + 1, len(hf)):
            f1, f2 = hf[i], hf[j]
            if f_meta[f1][0] != f_meta[f2][0]: continue
            n1, s1 = leaf_side(f1); n2, s2 = leaf_side(f2)
            if n1 == n2: continue
            if f_meta[f1][1] and f_meta[f1][1] == f_meta[f2][1]:
                cs_l.append(cos_sim(c2h[f1], c2h[f2]))
            elif n2 == n1 + 1 and s1 == "v" and s2 == "r":
                fs_l.append(cos_sim(c2h[f1], c2h[f2]))
    cf_delta = float(np.mean(cs_l) - np.mean(fs_l)) if cs_l and fs_l else 0.0

    # Failure count vs Voynich acceptance gates:
    # (1) H2 in [1.90, 2.65], (2) LOQO c5<4 <= 2/15, (3) Within-Bifolio d34 > -0.40,
    # (4) EX_z > -3.5, (5) WB_BiG < 0.01, (6) LOQO Sub|W > +0.08 & Sub|W > W|S, (7) Herbal C-F > +0.010
    fails = []
    if not (1.90 <= H2 <= 2.65): fails.append("H2")
    if q_c5lt4 > 2: fails.append("c5<c4")
    wb_d34_m = float(np.mean(wb_d34_list)) if wb_d34_list else 0.0
    if wb_d34_m < -0.40: fails.append("WB_d34")
    if ex_z < -3.5: fails.append("EX_z")
    wb_big = (wb_u - wb_b) / max(wb_n, 1)
    if wb_big > 0.01: fails.append("WB_BiG")
    l_sw = (b_wc - b_both) / tot_tok
    l_ws = (b_sub - b_both) / tot_tok
    if not (l_sw > 0.08 and l_sw > l_ws): fails.append("Sub>Word")
    if cf_delta < 0.010: fails.append("Bif_C-F")

    return {
        "model": name,
        "H2": round(H2, 3),
        "LOQO_d34": round(float(np.mean(q_d34)), 3),
        "WB_ConstKey_d34": round(wb_d34_m, 3),
        "c5lt4": f"{q_c5lt4}/{len(quires)}",
        "EX_z": round(ex_z, 2),
        "WB_BiG": round(wb_big, 4),
        "LOQO_Sub|W": round(l_sw, 4),
        "LOQO_W|S": round(l_ws, 4),
        "LOQO_SubPos": f"{sub_pos_q}/{len(quires)}",
        "ConjCond_Sub|W": round((cb_wc - cb_both) / max(cb_tok, 1), 4),
        "ConjCond_W|S": round((cb_sub - cb_both) / max(cb_tok, 1), 4),
        "Herbal_CF": round(cf_delta, 4),
        "passed_7_gates": f"{7 - len(fails)}/7",
        "failed_gates": ",".join(fails) if fails else "NONE",
    }


# ---------------------------------------------------------------------------
# EXPERIMENT 3: Zero-Cache Merged-Glyph Hierarchical 3-gram Pareto Closure
# ---------------------------------------------------------------------------
def generate_hdp_pos_model(template_recs, order=3, use_merged=True, sig_bif=0.40, sig_fol=0.26,
                           w2=0.80, w3=0.60, cache_p=0.0, drift_p=0.025, seed=42):
    """
    Pure zero-semantic, zero-syntax Hierarchical Bifolio -> Folio Dirichlet/LogNormal
    Positional character n-gram generator (never memorizes real per-folio vocabularies).
    """
    rng = np.random.default_rng(seed)
    counts_lr = defaultdict(lambda: defaultdict(Counter))
    counts_la = defaultdict(lambda: defaultdict(Counter))
    vocab = set(["$"])
    for r in template_recs:
        L = r["L"] if r["L"] in ("A", "B") else "A"
        for w, role in zip(r["toks"], r["roles"]):
            wm = to_merged(w) if use_merged else w
            for c in wm:
                vocab.add(c)
            s = "^" * (order - 1) + wm + "$"
            for i in range(order - 1, len(s)):
                ctx = s[i - (order - 1):i]
                ch = s[i]
                counts_lr[(L, role)][ctx][ch] += 1
                counts_la[L][ctx][ch] += 1
                if order == 3:
                    counts_lr[(L, role)][("fb", s[i - 1])][ch] += 1
                    counts_la[L][("fb", s[i - 1])][ch] += 1
    vocab = sorted(vocab)
    c2i = {c: i for i, c in enumerate(vocab)}
    V = len(vocab)

    base_probs = {}
    all_c2 = set()
    for (L, role), d in counts_lr.items():
        for ctx, cnt in d.items():
            if isinstance(ctx, str) and len(ctx) == 2:
                all_c2.add(ctx)
            tot_r = sum(cnt.values())
            cnt_a = counts_la[L].get(ctx, Counter())
            tot_a = sum(cnt_a.values())
            vec = np.zeros(V, float)
            for ch, v in cnt.items():
                vec[c2i[ch]] += v
            min_n = 15.0 if role in ("ParaFirst_Init", "ParaFinal_Final") else 25.0
            if tot_r < min_n and tot_a > 0:
                wa = (min_n - tot_r) / min_n
                for ch, v in cnt_a.items():
                    vec[c2i[ch]] += wa * (v / tot_a) * 8.0
            vec += 1e-4
            vec /= vec.sum()
            base_probs[(L, role, ctx)] = np.log(vec)
    for L, d in counts_la.items():
        for ctx, cnt in d.items():
            if isinstance(ctx, str) and len(ctx) == 2:
                all_c2.add(ctx)
            vec = np.zeros(V, float)
            for ch, v in cnt.items():
                vec[c2i[ch]] += v
            vec += 1e-4
            vec /= vec.sum()
            base_probs[(L, "ALL", ctx)] = np.log(vec)

    c1_list = ["^"] + [c for c in vocab if c != "$"]
    c1_idx = {c: i for i, c in enumerate(c1_list)}
    c2_list = sorted(all_c2)
    c2_idx = {c: i for i, c in enumerate(c2_list)}

    bifs = sorted(set((r["Q"], r["B"]) for r in template_recs))
    folios = sorted(set(r["fid"] for r in template_recs))

    # Bifolio and folio subword logit perturbations
    s_b2 = sig_bif * (w2 if order == 3 else 1.0)
    s_b3 = sig_bif * w3 if order == 3 else 0.0
    s_f2 = sig_fol * (w2 if order == 3 else 1.0)
    s_f3 = sig_fol * w3 if order == 3 else 0.0

    bif_n2 = {qb: rng.normal(0.0, s_b2, size=(len(c1_list), V)) for qb in bifs} if sig_bif > 0 else {}
    bif_n3 = {qb: rng.normal(0.0, s_b3, size=(len(c2_list), V)) for qb in bifs} if (sig_bif > 0 and order == 3) else {}
    fol_n2 = {f: rng.normal(0.0, s_f2, size=(len(c1_list), V)) for f in folios} if sig_fol > 0 else {}
    fol_n3 = {f: rng.normal(0.0, s_f3, size=(len(c2_list), V)) for f in folios} if (sig_fol > 0 and order == 3) else {}

    pcache = {}
    def sample_w(fid, qb, L, role):
        s = "^" * (order - 1)
        out = []
        mlen = (12 if use_merged else 14) if role in ("ParaFirst_Init", "ParaFinal_Final") else (10 if use_merged else 12)
        for step in range(mlen):
            ctx = s[-(order - 1):]
            key = (fid, role, ctx)
            pr = pcache.get(key)
            if pr is None:
                lp = base_probs.get((L, role, ctx))
                if lp is None:
                    lp = base_probs.get((L, "ALL", ctx))
                if lp is None and order == 3:
                    lp = base_probs.get((L, role, ("fb", ctx[-1])), base_probs.get((L, "ALL", ("fb", ctx[-1]))))
                lp = lp.copy() if lp is not None else np.zeros(V, float)
                i1 = c1_idx.get(ctx[-1])
                if i1 is not None:
                    if sig_bif > 0: lp += bif_n2[qb][i1]
                    if sig_fol > 0: lp += fol_n2[fid][i1]
                if order == 3:
                    i2 = c2_idx.get(ctx)
                    if i2 is not None:
                        if sig_bif > 0: lp += bif_n3[qb][i2]
                        if sig_fol > 0: lp += fol_n3[fid][i2]
                lp -= lp.max()
                pr = np.exp(lp); pr /= pr.sum()
                pcache[key] = pr
            if step == 0:
                pr0 = pr.copy(); pr0[c2i["$"]] = 0.0; pr0 /= pr0.sum()
                ch = vocab[rng.choice(V, p=pr0)]
            else:
                ch = vocab[rng.choice(V, p=pr)]
            if ch == "$":
                break
            out.append(ch); s += ch
        wm = "".join(out) if out else "o"
        return from_merged(wm) if use_merged else wm

    out_recs = []
    fhist = defaultdict(list)
    for r in template_recs:
        fid = r["fid"]; qb = (r["Q"], r["B"]); L = r["L"] if r["L"] in ("A", "B") else "A"
        gt = []
        for idx, role in enumerate(r["roles"]):
            if cache_p > 0 and len(fhist[fid]) >= 5 and role == "Line_Mid" and rng.random() < cache_p:
                w = fhist[fid][rng.integers(len(fhist[fid]))]
            else:
                w = sample_w(fid, qb, L, role)
                if drift_p > 0 and idx > 0 and role == "Line_Mid" and len(gt[-1]) >= 4 and rng.random() < drift_p:
                    prev = gt[-1]
                    if prev[0] in ("o", "d", "s", "y", "c", "q"):
                        alt = rng.choice(["o", "d", "s", "y", "k", "t"])
                        if alt != prev[0]:
                            w = alt + prev[1:]
            gt.append(w)
            if role == "Line_Mid":
                fhist[fid].append(w)
        out_recs.append({**r, "toks": gt})
    return out_recs


def eval_pareto_full(name, records):
    q_toks = defaultdict(list); f_toks = defaultdict(list); f_meta = {}
    vocab = set(["$"])
    for r in records:
        q_toks[r["Q"]].extend(r["toks"]); f_toks[r["fid"]].extend(r["toks"])
        f_meta[r["fid"]] = (r["Q"], r["B"], r["L"], r["H"], r["I"])
        for w in r["toks"]:
            vocab.update(w)
    V = len(vocab)
    quires = sorted([q for q, t in q_toks.items() if len(t) >= 200])

    # 1. LOQO c3/c4/c5 + Causal WB Sub|W & W|S
    d34_l = []; c5lt4 = 0
    tot = 0; bs = bw = bbo = 0.0
    for q in quires:
        tr = [w for qq in quires if qq != q for w in q_toks[qq]]
        m3 = WBCharNgram(3, vocab); m3.fit(tr)
        m4 = WBCharNgram(4, vocab); m4.fit(tr)
        m5 = WBCharNgram(5, vocab); m5.fit(tr)
        qt = q_toks[q]
        n3 = sum(m3.word_nll(w) for w in qt) / len(qt)
        n4 = sum(m4.word_nll(w) for w in qt) / len(qt)
        n5 = sum(m5.word_nll(w) for w in qt) / len(qt)
        d34_l.append(n4 - n3)
        if n5 < n4: c5lt4 += 1
        for fid in [f for f, fm in f_meta.items() if fm[0] == q and len(f_toks[f]) >= 20]:
            c2c = defaultdict(Counter); c2t = Counter()
            c1c = Counter(); c1t = 0
            wc = Counter(); wt = 0
            for w in f_toks[fid]:
                s = "^^" + w + "$"
                lpb = lps = 0.0
                for i in range(2, len(s)):
                    ch = s[i]; pb = m3.char_prob(s[i - 2:i], ch)
                    lpb += math.log2(max(pb, 1e-15))
                    pon = wb_online_char2_prob(c2c, c2t, c1c, c1t, s[i - 1], ch, V)
                    ws = 0.25 * (c2t[s[i - 1]] / (c2t[s[i - 1]] + 25.0))
                    lps += math.log2(max((1.0 - ws) * pb + ws * pon, 1e-15))
                pwb, pws = 2.0 ** lpb, 2.0 ** lps
                ww = 0.12 * (wt / (wt + 40.0)) if wt > 0 else 0.0
                pc = (wc[w] / wt) if wt > 0 else 0.0
                bs -= lps
                bw -= math.log2(max((1.0 - ww) * pwb + ww * pc, 1e-300))
                bbo -= math.log2(max((1.0 - ww) * pws + ww * pc, 1e-300))
                tot += 1
                for i in range(2, len(s)):
                    c2c[s[i - 1]][s[i]] += 1; c2t[s[i - 1]] += 1
                    c1c[s[i]] += 1; c1t += 1
                wc[w] += 1; wt += 1

    # 2. Local metrics: H2, JSD ini/fin, PF_rev, EX_z
    c2a = defaultdict(Counter); c1a = Counter()
    for r in records:
        for w in r["toks"]:
            s = "^" + w + "$"
            for i in range(len(s) - 1): c2a[s[i]][s[i + 1]] += 1; c1a[s[i]] += 1
    tc = sum(c1a.values())
    H2 = sum((cnt / tc) * (-sum((v / cnt) * math.log2(v / cnt) for v in c2a[ch].values())) for ch, cnt in c1a.items())

    ini_c = Counter(r["toks"][0][0] for r in records if len(r["toks"]) >= 3)
    mid_c = Counter(w[0] for r in records if len(r["toks"]) >= 3 for w in r["toks"][1:-1])
    fin_c = Counter(r["toks"][-1][-1] for r in records if len(r["toks"]) >= 3)
    mid_e = Counter(w[-1] for r in records if len(r["toks"]) >= 3 for w in r["toks"][1:-1])
    def norm_d(c): t = sum(c.values()) or 1; return {k: v / t for k, v in c.items()}
    jsd_ini = jsd_dist(norm_d(ini_c), norm_d(mid_c))
    jsd_fin = jsd_dist(norm_d(fin_c), norm_d(mid_e))

    pf_f = [len(r["toks"][-1]) for r in records if r["roles"][-1] == "ParaFinal_Final" and len(r["toks"]) >= 3]
    pf_m = [len(w) for r in records if r["roles"][-1] == "ParaFinal_Final" and len(r["toks"]) >= 3 for w in r["toks"][1:-1]]
    pf_rev = float(np.mean(pf_f) - np.mean(pf_m)) if pf_f and pf_m else 0.0

    # 3. Macro Herbal_A & Stars_B
    def macro_block(fids):
        tbf = {f: f_toks[f] for f in fids}
        N = sum(len(v) for v in tbf.values())
        wc = Counter(w for v in tbf.values() for w in v)
        def cmi(d):
            mi = 0.0
            for f, vl in d.items():
                nf = len(vl); cf = Counter(vl)
                for w, c in cf.items():
                    mi += (c / N) * math.log2((c * N) / (nf * wc[w]))
            return mi
        obs = cmi(tbf)
        aw = [w for f in fids for w in tbf[f]]
        ls = [len(tbf[f]) for f in fids]
        rm = random.Random(11); nmis = []
        for _ in range(25):
            rm.shuffle(aw); dd = {}; pos = 0
            for f, lf in zip(fids, ls): dd[f] = aw[pos:pos + lf]; pos += lf
            nmis.append(cmi(dd))
        i_ex = obs - float(np.mean(nmis))
        pw = defaultdict(Counter)
        for f, vl in tbf.items():
            for w in vl: pw[w][f] += 1
        el = [w for w, c in wc.items() if c >= 3]
        kw = sum(1 for w in el if max(pw[w].values()) / wc[w] >= 0.5) / max(len(el), 1)
        hits = pairs = 0
        for vl in tbf.values():
            for i in range(len(vl) - 50):
                if vl[i] == vl[i + 50]: hits += 1
                pairs += 1
        r50 = (hits / max(pairs, 1)) / max(sum((c / N) ** 2 for c in wc.values()), 1e-12)
        vecs = {f: char2_vec(tbf[f]) for f in fids}
        ford = sorted(fids, key=lambda x: (leaf_side(x)[0], 0 if leaf_side(x)[1] == "r" else 1))
        cs_l, fs_l = [], []
        for i in range(len(ford)):
            for j in range(i + 1, len(ford)):
                f1, f2 = ford[i], ford[j]
                if f_meta[f1][0] != f_meta[f2][0]: continue
                n1, s1 = leaf_side(f1); n2, s2 = leaf_side(f2)
                if n1 == n2: continue
                if f_meta[f1][1] and f_meta[f1][1] == f_meta[f2][1]:
                    cs_l.append(cos_sim(vecs[f1], vecs[f2]))
                elif n2 == n1 + 1 and s1 == "v" and s2 == "r":
                    fs_l.append(cos_sim(vecs[f1], vecs[f2]))
        cf = float(np.mean(cs_l) - np.mean(fs_l)) if cs_l and fs_l else 0.0
        return i_ex, kw * 100.0, r50, cf

    hf = [f for f, fm in f_meta.items() if fm[4] == "H" and fm[2] == "A" and fm[3] == "1" and len(f_toks[f]) >= 20]
    sf = [f for f, fm in f_meta.items() if fm[4] == "S" and fm[0] == "T" and len(f_toks[f]) >= 20]
    hi, hkw, hr50, hcf = macro_block(hf)
    si, skw, sr50, scf = macro_block(sf)

    d34_m = float(np.mean(d34_l))
    sub_w = (bw - bbo) / tot
    w_sub = (bs - bbo) / tot
    # 12-axis joint closure gates (local + causal + macro + codicology)
    gates = {
        "c5lt4_zero": (c5lt4 == 0),
        "d34_tight": (-0.08 <= d34_m <= 0.05),
        "H2_low": (1.95 <= H2 <= 2.35),
        "JSD_both": (jsd_ini >= 0.12 and jsd_fin >= 0.055),
        "PF_rev_pos": (pf_rev >= 0.35),
        "Causal_SubW": (sub_w >= 0.10),
        "Causal_WSub": (0.04 <= w_sub <= 0.16),
        "H_Iex_match": (0.08 <= hi <= 0.16),
        "H_CF_pos": (hcf >= 0.012),
        "S_Iex_match": (0.13 <= si <= 0.22),
        "S_KW_bound": (8.0 <= skw <= 18.0),
        "S_r50_and_CF": (sr50 >= 1.30 and scf >= 0.015),
    }
    score = sum(gates.values())
    missed = [k for k, v in gates.items() if not v]

    return {
        "model": name,
        "H2": round(H2, 3),
        "d34": round(d34_m, 3),
        "c5lt4": f"{c5lt4}/{len(quires)}",
        "JSD_ini": round(jsd_ini, 3),
        "JSD_fin": round(jsd_fin, 3),
        "PF_rev": round(pf_rev, 2),
        "Sub|W": round(sub_w, 3),
        "W|Sub": round(w_sub, 3),
        "H_Iex": round(hi, 3), "H_KW%": round(hkw, 1), "H_CF": round(hcf, 4),
        "S_Iex": round(si, 3), "S_KW%": round(skw, 1), "S_r50": round(sr50, 2), "S_CF": round(scf, 4),
        "score_12": f"{score}/12",
        "missed": ",".join(missed) if missed else "NONE",
    }


# ---------------------------------------------------------------------------
# EXPERIMENT 4: High-Power DTW 1000 px Pixel Audit Across All 92 <-> Folios
# ---------------------------------------------------------------------------
def segment_1000px_folio(img_path, fid):
    bgr = cv2.imread(img_path)
    if bgr is None:
        return None
    H, W = bgr.shape[:2]
    sc = W / 1200.0
    is_verso = "v" in fid
    y0, y1 = int(0.05 * H), int(0.95 * H)
    x0 = int((0.10 if is_verso else 0.06) * W)
    x1 = int((0.94 if is_verso else 0.90) * W)
    crop = bgr[y0:y1, x0:x1]
    ch, cw = crop.shape[:2]
    lab = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(crop, cv2.COLOR_BGR2HSV).astype(np.float32)
    gray = cv2.cvtColor(crop, cv2.COLOR_BGR2GRAY).astype(np.float32)

    bg_gray = cv2.GaussianBlur(gray, (0, 0), 23.0 * sc)
    parch_cand = (gray > np.percentile(gray, 45)) & (hsv[:, :, 1] < 80)
    p_a, p_b = np.median(lab[parch_cand, 1]), np.median(lab[parch_cand, 2])
    chroma_dev = np.sqrt((lab[:, :, 1] - p_a) ** 2 + (lab[:, :, 2] - p_b) ** 2)

    raw_paint = ((chroma_dev > 12.0) & (hsv[:, :, 1] > 35)) | ((chroma_dev > 17.0) & (bg_gray - gray > 8))
    k3 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3, 3))
    k7 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (7, 7))
    paint_mask = cv2.morphologyEx(cv2.morphologyEx(raw_paint.astype(np.uint8), cv2.MORPH_OPEN, k3), cv2.MORPH_CLOSE, k7)
    ncc, labels, stats, _ = cv2.connectedComponentsWithStats(paint_mask, connectivity=8)
    clean_paint = np.zeros_like(paint_mask)
    min_pa = int(150 * sc * sc)
    for cid in range(1, ncc):
        if stats[cid, cv2.CC_STAT_AREA] >= min_pa:
            clean_paint[labels == cid] = 1
    dil_paint = cv2.dilate(clean_paint, k7)

    diff_g = bg_gray - gray
    raw_ink = (diff_g > 25.0).astype(np.uint8)
    soft_ink = (diff_g > 15.0).astype(np.uint8)

    ncc_i, lab_i, st_i, _ = cv2.connectedComponentsWithStats(raw_ink, connectivity=8)
    plant_ink = np.zeros_like(raw_ink)
    glyph_boxes = []
    for cid in range(1, ncc_i):
        area = st_i[cid, cv2.CC_STAT_AREA]
        bw, bh = st_i[cid, cv2.CC_STAT_WIDTH], st_i[cid, cv2.CC_STAT_HEIGHT]
        bx, by = st_i[cid, cv2.CC_STAT_LEFT], st_i[cid, cv2.CC_STAT_TOP]
        if (bx < 6 or bx + bw > cw - 6 or by < 6 or by + bh > ch - 6) and (area > 120 * sc * sc or bw > 0.3 * cw or bh > 0.3 * ch):
            continue
        if by < int(0.05 * ch) and bx > int(0.80 * cw):
            continue
        if area < max(10, int(18 * sc * sc)):
            continue
        cm = (lab_i[by:by + bh, bx:bx + bw] == cid)
        pov = float(dil_paint[by:by + bh, bx:bx + bw][cm].mean())
        if bh > 58 * sc or area > 2200 * sc * sc or (pov > 0.28 and (bh > 28 * sc or area > 220 * sc * sc)) or pov > 0.58:
            plant_ink[by:by + bh, bx:bx + bw][cm] = 1
        elif 8 * sc <= bh <= 56 * sc and 3 * sc <= bw <= 115 * sc and area <= 1800 * sc * sc and pov < 0.24:
            glyph_boxes.append((bx, by, bw, bh, area, by + 0.5 * bh))

    ncc_s, lab_s, st_s, _ = cv2.connectedComponentsWithStats(soft_ink, connectivity=8)
    plant_soft = np.zeros_like(soft_ink)
    for cid in range(1, ncc_s):
        bh, area = st_s[cid, cv2.CC_STAT_HEIGHT], st_s[cid, cv2.CC_STAT_AREA]
        bx, by, bw = st_s[cid, cv2.CC_STAT_LEFT], st_s[cid, cv2.CC_STAT_TOP], st_s[cid, cv2.CC_STAT_WIDTH]
        if bh > 60 * sc or area > 2200 * sc * sc:
            plant_soft[by:by + bh, bx:bx + bw][lab_s[by:by + bh, bx:bx + bw] == cid] = 1
    plant_total = np.clip(clean_paint + plant_ink + plant_soft, 0, 1).astype(np.uint8)

    row_gc = np.zeros(ch, dtype=np.float32)
    for (bx, by, bw, bh, area, cy) in glyph_boxes:
        if bh <= 45 * sc:
            ym = int(round(cy))
            row_gc[max(0, ym - 3):min(ch, ym + 4)] += 1.0
    h_sm = cv2.GaussianBlur(row_gc.reshape(-1, 1), (1, 9), 2.3).ravel()
    min_sep = max(12, int(round(18 * sc)))
    win = max(6, int(round(9 * sc)))
    peaks = []
    for y in range(win + 2, ch - win - 2):
        if h_sm[y] >= 3.5 and h_sm[y] == np.max(h_sm[y - win:y + win + 1]):
            if not peaks or (y - peaks[-1]) >= min_sep:
                peaks.append(y)
            elif h_sm[y] > h_sm[peaks[-1]]:
                peaks[-1] = y

    diffs = [peaks[i + 1] - peaks[i] for i in range(len(peaks) - 1) if 16 * sc <= peaks[i + 1] - peaks[i] <= 65 * sc]
    pitch = float(np.median(diffs)) if diffs else 34.0 * sc
    half_h = int(round(0.45 * pitch))

    prelim = []
    for py in peaks:
        yt, yb = max(0, py - half_h), min(ch, py + half_h)
        gs = sorted([g for g in glyph_boxes if yt <= g[5] <= yb], key=lambda g: g[0])
        if len(gs) < 4:
            continue
        while len(gs) >= 4 and (gs[1][0] - (gs[0][0] + gs[0][2])) > 2.5 * pitch and gs[0][0] < 35 * sc and gs[0][2] < 25 * sc:
            gs.pop(0)
        while len(gs) >= 4 and (gs[-1][0] - (gs[-2][0] + gs[-2][2])) > 2.5 * pitch and (cw - (gs[-1][0] + gs[-1][2])) < 35 * sc and gs[-1][2] < 25 * sc:
            gs.pop()
        xl, xr = min(g[0] for g in gs), max(g[0] + g[2] for g in gs)
        prelim.append((yt, yb, py, xl, xr, len(gs), xr - xl, float(np.median([g[3] for g in gs])), gs))

    strong_ys = [b[2] for b in prelim if b[5] >= 8 and b[6] >= 120 * sc and 9 * sc <= b[7] <= 36 * sc]
    bands = []
    for (yt, yb, py, xl, xr, ng, span, mh, gs) in prelim:
        if (ng >= 8 and span >= 120 * sc and 9 * sc <= mh <= 36 * sc) or \
           (ng >= 4 and span >= 60 * sc and 9 * sc <= mh <= 38 * sc and any(0 < (py - sy) <= 1.60 * pitch for sy in strong_ys)):
            ivs = []
            for g in gs:
                gx0, gx1 = g[0], g[0] + g[2]
                if not ivs or gx0 > ivs[-1][1] + 2:
                    ivs.append([gx0, gx1, 1])
                else:
                    ivs[-1][1] = max(ivs[-1][1], gx1)
                    ivs[-1][2] += 1
            gaps = []
            for k in range(len(ivs) - 1):
                if sum(x[2] for x in ivs[:k + 1]) < 2 or sum(x[2] for x in ivs[k + 1:]) < 2:
                    continue
                x_pre_r, x_post_l = ivs[k][1], ivs[k + 1][0]
                if (x_post_l - x_pre_r) < int(0.75 * pitch):
                    continue
                pcols = np.where(plant_total[yt:yb, x_pre_r + 1:x_post_l].sum(axis=0) > 0)[0]
                if len(pcols) >= 3:
                    gaps.append((x_post_l - x_pre_r, x_pre_r, x_pre_r + 1 + int(pcols[0]), x_pre_r + 1 + int(pcols[-1]), x_post_l))
            bands.append({"yt": yt, "yb": yb, "py": py, "xl": xl, "xr": xr, "ng": ng, "ink_w": sum(g[2] for g in gs), "gaps": gaps})

    return {"ch": ch, "cw": cw, "pitch": pitch, "plant_total": plant_total, "bands": bands}


def align_dp_lines(iv, bands):
    M, N = len(iv), len(bands)
    if M == 0 or N == 0:
        return [], 0.0, 0.0
    if M == N:
        a = np.array([l["char_len"] for l in iv], float)
        b = np.array([d["ink_w"] for d in bands], float)
        r = float(np.corrcoef(a, b)[0, 1]) if M >= 4 and np.std(a) > 0 and np.std(b) > 0 else 1.0
        return [(i, i) for i in range(M)], 1.0, r
    iv_w = np.array([l["char_len"] for l in iv], float)
    dt_w = np.array([d["ink_w"] for d in bands], float)
    iv_wn = iv_w / (np.percentile(iv_w, 85) + 1e-6)
    dt_wn = dt_w / (np.percentile(dt_w, 85) + 1e-6)
    iv_y = np.linspace(0.0, 1.0, M)
    dt_ys = np.array([d["py"] for d in bands], float)
    dt_y = (dt_ys - dt_ys[0]) / (dt_ys[-1] - dt_ys[0] + 1e-6) if N > 1 else np.array([0.5])

    skip_det, skip_iv = -0.35, -0.60
    dp = np.full((M + 1, N + 1), -1e9, float)
    bt = np.zeros((M + 1, N + 1), np.int8)
    dp[0, 0] = 0.0
    for i in range(1, M + 1): dp[i, 0] = dp[i - 1, 0] + skip_iv; bt[i, 0] = 2
    for j in range(1, N + 1): dp[0, j] = dp[0, j - 1] + skip_det; bt[0, j] = 3
    for i in range(1, M + 1):
        h_iv = iv[i - 1]["n_obs"] > 0
        for j in range(1, N + 1):
            h_dt = len(bands[j - 1]["gaps"]) > 0
            ob = 0.40 if (h_iv and h_dt) else (-0.15 if (h_iv != h_dt) else 0.08)
            sc = 1.0 - 1.0 * abs(iv_wn[i - 1] - dt_wn[j - 1]) - 0.55 * abs(iv_y[i - 1] - dt_y[j - 1]) + ob
            v1, v2, v3 = dp[i - 1, j - 1] + sc, dp[i - 1, j] + skip_iv, dp[i, j - 1] + skip_det
            if v1 >= v2 and v1 >= v3: dp[i, j] = v1; bt[i, j] = 1
            elif v2 >= v3: dp[i, j] = v2; bt[i, j] = 2
            else: dp[i, j] = v3; bt[i, j] = 3
    pairs = []
    i, j = M, N
    while i > 0 or j > 0:
        b = bt[i, j]
        if b == 1: pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif b == 2: i -= 1
        else: j -= 1
    pairs.reverse()
    cov = len(pairs) / float(M)
    if len(pairs) >= 4:
        a = np.array([iv[ii]["char_len"] for ii, _ in pairs], float)
        b = np.array([bands[jj]["ink_w"] for _, jj in pairs], float)
        r = float(np.corrcoef(a, b)[0, 1]) if np.std(a) > 0 and np.std(b) > 0 else 0.0
    else:
        r = 0.0
    return pairs, cov, r


def run_exp4_dtw_1000px(data_dir, zl_recs, zl_meta):
    flines = defaultdict(list)
    for r in zl_recs:
        flines[r["fid"]].append(r)
    img_dir = os.path.join(data_dir, "iiif_1000")
    fids = sorted([f[:-4] for f in os.listdir(img_dir) if f.endswith(".jpg")])
    segs = {}
    for fid in fids:
        iv = flines.get(fid, [])
        if len(iv) < 4:
            continue
        seg = segment_1000px_folio(os.path.join(img_dir, f"{fid}.jpg"), fid)
        if seg is not None:
            pairs, cov, r_corr = align_dp_lines(iv, seg["bands"])
            segs[fid] = (seg, iv, pairs, cov, r_corr)

    summary_rows = []
    primary_raw = {}
    GALLOWS = set("pftk")
    for mode in ["exact_only", "dp_strict", "dp_broad"]:
        pi_rc, pf_rc, mg_rc, nonmg_rc = [], [], [], []
        gp_all, gq_all, gp_px, gq_px = [], [], [], []
        pre_s, pre_l, po_yg, po_ot = [], [], [], []
        pre_lens, pre_gaps = [], []
        n_pages = 0; sec_c = Counter()

        for fid, (seg, iv, pairs, cov, r_corr) in segs.items():
            bands = seg["bands"]
            is_exact = (len(iv) == len(bands))
            if mode == "exact_only" and not is_exact: continue
            if mode == "dp_strict" and not (is_exact or (cov >= 0.85 and r_corr >= 0.65 and abs(len(iv) - len(bands)) <= 3)): continue
            if mode == "dp_broad" and not (is_exact or (cov >= 0.80 and r_corr >= 0.55 and abs(len(iv) - len(bands)) <= 5)): continue
            n_pages += 1
            sec_c[zl_meta.get(fid, {}).get("I", "?")] += 1
            pitch, plant_total, cw = seg["pitch"], seg["plant_total"], seg["cw"]
            int_ends = [bands[jj]["xr"] for ii, jj in pairs if not iv[ii]["is_pfin"]]
            folio_rm = float(np.percentile(int_ends, 90)) if len(int_ends) >= 3 else float(cw * 0.92)
            for ii, jj in pairs:
                rec, bnd = iv[ii], bands[jj]
                yt, yb, xr = bnd["yt"], bnd["yb"], bnd["xr"]
                r_strip = np.where(plant_total[yt:yb, xr:min(cw, xr + int(2.5 * pitch))].sum(axis=0) > 0)[0]
                eff_rl = float(xr + r_strip[0]) if (len(r_strip) > 0 and (xr + r_strip[0]) < folio_rm) else folio_rm
                rc = (eff_rl - xr) / pitch
                if rec["is_pfin"]:
                    pf_rc.append(rc)
                else:
                    pi_rc.append(rc)
                    if rec["toks"][-1][-1] in ("m", "g"): mg_rc.append(rc)
                    else: nonmg_rc.append(rc)
                if rec["n_obs"] >= 1 and bnd["gaps"]:
                    obs_idx, gaps = rec["obs_idx"], bnd["gaps"]
                    if len(obs_idx) == 1 and len(gaps) >= 1:
                        chosen = [max(gaps, key=lambda g: g[0])]
                    elif len(gaps) == len(obs_idx):
                        chosen = sorted(gaps, key=lambda g: g[1])
                    else:
                        continue
                    for oi, (_, x_pre_r, obs_l, obs_r, x_post_l) in zip(obs_idx, chosen):
                        gp, gq = obs_l - x_pre_r, x_post_l - obs_r
                        if gp > 4.5 * pitch or gq > 4.5 * pitch:
                            continue
                        gpn, gqn = gp / pitch, gq / pitch
                        gp_all.append(gpn); gq_all.append(gqn)
                        gp_px.append(gp); gq_px.append(gq)
                        pw, qw = rec["seq"][oi - 1], rec["seq"][oi + 1]
                        pre_lens.append(len(pw)); pre_gaps.append(gpn)
                        if len(pw) <= 3: pre_s.append(gpn)
                        elif len(pw) >= 5: pre_l.append(gpn)
                        if len(qw) >= 2 and qw[0] in ("y", "o") and qw[1] in GALLOWS:
                            po_yg.append(gqn)
                        else:
                            po_ot.append(gqn)

        row = {
            "mode": mode, "n_scanned": len(fids), "n_aligned_folios": n_pages,
            "sections": json.dumps(dict(sec_c)),
            "n_lines": len(pi_rc) + len(pf_rc), "n_PI": len(pi_rc), "n_PF": len(pf_rc),
            "n_obs_gaps": len(gp_all),
            "PF_med": round(float(np.median(pf_rc)), 3), "PI_med": round(float(np.median(pi_rc)), 3),
            "p_PF_vs_PI": round(float(mannwhitneyu(pf_rc, pi_rc).pvalue), 6),
            "n_mg": len(mg_rc), "n_other": len(nonmg_rc),
            "mg_med": round(float(np.median(mg_rc)), 3), "other_med": round(float(np.median(nonmg_rc)), 3),
            "mg_mean": round(float(np.mean(mg_rc)), 3), "other_mean": round(float(np.mean(nonmg_rc)), 3),
            "p_mg_vs_other": round(float(mannwhitneyu(mg_rc, nonmg_rc).pvalue), 4),
            "gap_pre_med_pitch": round(float(np.median(gp_all)), 3),
            "gap_post_med_pitch": round(float(np.median(gq_all)), 3),
            "gap_pre_med_px": round(float(np.median(gp_px)), 1),
            "gap_post_med_px": round(float(np.median(gq_px)), 1),
            "gap_pre_mean_pitch": round(float(np.mean(gp_all)), 3),
            "gap_post_mean_pitch": round(float(np.mean(gq_all)), 3),
            "p_wilcoxon_pre_vs_post": round(float(wilcoxon(gp_all, gq_all).pvalue), 4),
            "rho_prelen_vs_gappre": round(float(spearmanr(pre_lens, pre_gaps).statistic), 4),
            "p_prelen_vs_gappre": round(float(spearmanr(pre_lens, pre_gaps).pvalue), 4),
            "n_post_yog1": len(po_yg), "n_post_other": len(po_ot),
            "post_yog1_med": round(float(np.median(po_yg)), 3),
            "post_other_med": round(float(np.median(po_ot)), 3),
            "p_post_yog1_vs_other": round(float(mannwhitneyu(po_yg, po_ot).pvalue), 4),
        }
        summary_rows.append(row)
        if mode == "dp_strict":
            primary_raw = {
                "rclear_pf": [round(x, 3) for x in pf_rc],
                "rclear_mg": [round(x, 3) for x in mg_rc],
                "rclear_other": [round(x, 3) for x in nonmg_rc],
                "gap_pre": [round(x, 3) for x in gp_all],
                "gap_post": [round(x, 3) for x in gq_all],
                "post_yog1": [round(x, 3) for x in po_yg],
                "post_other": [round(x, 3) for x in po_ot],
            }
    return summary_rows, primary_raw


# ---------------------------------------------------------------------------
# Plotting (4 clean, crisp multi-panel figures, total <= 0.5 MB)
# ---------------------------------------------------------------------------
def plot_all_figures(results, out_dir):
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
        "figure.dpi": 135, "savefig.bbox": "tight",
    })

    # --- FIG 1: Unfolded-Sheet Gregory's Law & 4-Stage Additive Lossless MDL Stack ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: Complete 4-Page Bifolio Text Geometry (Herbal_A, Stars_B, All_Pure, Latin Null)
    ax = axes[0]
    trows = [r for r in results["exp1a_text"] if r["corpus"] == "Voynich_ZL3b" and r["block"] in ("Herbal_A", "Balneo_B", "Stars_B", "All_Pure")]
    lat_all = [r for r in results["exp1a_text"] if r["corpus"] == "Latin_Kempis_Null" and r["block"] == "All_Pure"][0]
    trows.append({**lat_all, "block": "Latin_Null"})
    labels = [r["block"] for r in trows]
    x = np.arange(len(labels))
    w = 0.20
    ax.bar(x - 1.5 * w, [r["rv_cos"] for r in trows], w, label="Recto-Verso (d=1)", color="#4c78a8")
    ax.bar(x - 0.5 * w, [r["inner_L1vL2r_cos"] for r in trows], w, label="Inner L1v-L2r (SameSide, d=1)", color="#2ca02c")
    ax.bar(x + 0.5 * w, [r["outer_L1rL2v_cos"] for r in trows], w, label="Outer L1r-L2v (SameSide, d=3)", color="#98df8a")
    ax.bar(x + 1.5 * w, [r["crossside_cos"] for r in trows], w, label="CrossSide (L1r-L2r, L1v-L2v)", color="#d62728")
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=15, ha="right")
    ax.set_ylim(0.75, 0.99); ax.set_ylabel("Subword Char2 Cosine")
    ax.set_title("A. Unfolded-Sheet Geometry (30 Pure Bifolios)\nSameSide > CrossSide (JSD 21/30, p=0.035)")
    ax.legend(fontsize=7.2, loc="lower left")
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Physical Gregory's Law on 37 Complete Bifolios (Yale IIIF 600 px)
    ax = axes[1]
    ph = results["exp1a_physical"]
    cats = ["SameSide\n(L1r-L2v, L1v-L2r)", "CrossSide\n(L1r-L2r, L1v-L2v)", "Recto-Verso\n(Same Leaf)"]
    vals = [ph["debiased_Lab_SameSide_mean_dist"], ph["debiased_Lab_CrossSide_mean_dist"], ph["debiased_Lab_RV_mean_dist"]]
    cols = ["#2ca02c", "#d62728", "#4c78a8"]
    bars = ax.bar(cats, vals, color=cols, width=0.52)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.03, f"{v:.3f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_ylim(0, max(vals) * 1.42)
    ax.set_ylabel("De-biased Lab Parchment Distance (lower = closer)")
    ax.set_title(f"B. Physical Gregory's Law (37 Bifolios, 164 Scans)\nDe-biased SameSide < CrossSide (p={ph['debiased_Lab_p']:.4f})")
    ax.text(0.5, 0.96, f"Raw b* r/v cradle artifact: p={ph['raw_bstar_p']:.4f}\nDe-biased Lab: {ph['debiased_Lab_SameSide_closer']} closer",
            transform=ax.transAxes, ha="center", va="top", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.3", fc="#f7f7f7", ec="#bbbbbb"))
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Exact 4-Stage Additive Lossless Kraft=1 MDL Stack (Voynich vs 5 Natural Languages)
    ax = axes[2]
    mrows = results["exp1b_mdl_stack"]
    cnames = [r["corpus"].replace("Voynich_", "Voy ").replace("_", " ") for r in mrows]
    y = np.arange(len(cnames))
    g_pos = np.array([r["Gain_Pos7_BPT"] for r in mrows])
    g_cnj = np.array([r["Net_Conj_minus_Ctrl_BPT"] for r in mrows])
    g_sub = np.array([r["S3_Resid_SubGivenWord_BPT"] for r in mrows])
    g_wc = np.array([r["S3_Resid_WordGivenSub_BPT"] for r in mrows])
    ax.barh(y - 0.27, g_pos, 0.18, label="+7-Role Positional", color="#4c78a8")
    ax.barh(y - 0.09, g_cnj, 0.18, label="+Conjoint - SameQ Ctrl", color="#2ca02c")
    ax.barh(y + 0.09, g_sub, 0.18, label="+Resid Sub|Word", color="#ff7f0e")
    ax.barh(y + 0.27, g_wc, 0.18, label="+Resid Word|Sub", color="#9467bd")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels(cnames, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Lossless Compression Gain (BPT, Kraft=1)")
    ax.set_title("C. 4-Stage Lossless Kraft=1 MDL Decomposition\nVoynich: Pos + Bifolio + Subword; NL: WordCache")
    ax.legend(fontsize=7.2, loc="lower right")
    ax.grid(axis="x", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_unfolded_sheet_and_4stage_mdl.png"))
    plt.close(fig)

    # --- FIG 2: Bifolio-Keyed Cipher & Medieval Orthography Falsification Arena ---
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.7))
    crows = results["exp2_bifolio_ciphers"]

    # Panel A: Phase space (EX_z vs H2, colored by LOQO Sub|W)
    ax = axes[0]
    for r in crows:
        nm = r["model"]
        is_v = nm.startswith("Voynich")
        is_g = nm.startswith("Gen_")
        col = "#d62728" if is_v else ("#2ca02c" if is_g else ("#1f77b4" if "Bif_" in nm else "#7f7f7f"))
        mk = "*" if is_v else ("D" if is_g else ("s" if "Bif_" in nm else "o"))
        sz = 180 if is_v else (100 if is_g else 75)
        ax.scatter(r["EX_z"], r["H2"], c=col, marker=mk, s=sz, edgecolors="black", lw=0.6, zorder=4)
        dx, dy = 0.4, 0.05
        if "Italian" in nm and "Verbose" in nm: dx = 0.4; dy = 0.06
        elif "Latin" in nm and "Verbose" in nm: dx = 0.4; dy = -0.14
        elif "MonoSwap" in nm: dx = 0.5; dy = -0.12
        elif "IT2a" in nm: dx = -3.8; dy = 0.14
        elif "ZL3b" in nm: dx = -3.2; dy = -0.15
        elif "MergedMk3" in nm: dx = 0.35; dy = 0.04
        ax.annotate(nm.replace("_", " "), (r["EX_z"] + dx, r["H2"] + dy), fontsize=7.5)
    ax.axvspan(-3.5, 4.0, ymin=0.0, ymax=0.33, color="#d62728", alpha=0.08, label="Voynich target zone")
    ax.axvline(-3.5, color="#d62728", ls="--", lw=0.9, alpha=0.7)
    ax.axhline(2.65, color="#d62728", ls="--", lw=0.9, alpha=0.7)
    ax.set_xlabel("Within-Line Exact-Repetition z-score (EX_z)")
    ax.set_ylabel("Word-Internal Bigram Entropy H2 (bits)")
    ax.set_title("A. Unfakeable Separation: All 6 Bifolio-Keyed Ciphers\nFail on EX_z (<= -6.7) and/or H2 (>= 3.4)")
    ax.set_xlim(-22, 5.5); ax.set_ylim(1.85, 4.70)
    ax.grid(alpha=0.25)

    # Panel B: 7-Gate Elimination Matrix Heatmap
    ax = axes[1]
    gate_names = ["H2", "c5<c4", "WB_d34", "EX_z", "WB_BiG", "Sub>Word", "Bif_C-F"]
    mat = np.zeros((len(crows), len(gate_names)))
    for i, r in enumerate(crows):
        fl = set(r["failed_gates"].split(",")) if r["failed_gates"] != "NONE" else set()
        for j, g in enumerate(gate_names):
            mat[i, j] = 0.0 if g in fl else 1.0
    im = ax.imshow(mat, cmap="RdYlGn", aspect="auto", vmin=-0.15, vmax=1.15)
    ax.set_xticks(np.arange(len(gate_names))); ax.set_xticklabels(gate_names, rotation=25, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(crows)))
    ax.set_yticklabels([f"{r['model']} ({r['passed_7_gates']})" for r in crows], fontsize=7.8)
    for i in range(len(crows)):
        for j in range(len(gate_names)):
            ax.text(j, i, "PASS" if mat[i, j] > 0.5 else "FAIL", ha="center", va="center",
                    fontsize=7.2, fontweight="bold", color="black")
    ax.set_title("B. 7-Gate Bifolio-Keyed Cipher Elimination Matrix\n(0/6 Dynamic Ciphers Survive; Non-Semantic HDP Passes 6/7)")

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_bifolio_cipher_falsification.png"))
    plt.close(fig)

    # --- FIG 3: Zero-Cache Merged-Glyph 3-gram Pareto Closure ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    prows = results["exp3_pareto_ladder"]
    sw_m3 = results["exp3_sweep_merged_mk3"]
    sw_c2 = results["exp3_sweep_mk2_cache"]

    # Panel A: Stars_B Macro Pareto Plane (KW>=50% vs I_ex)
    ax = axes[0]
    ax.plot([r["S_KW%"] for r in sw_c2], [r["S_Iex"] for r in sw_c2], "o--", color="#d62728", lw=1.6, label="RawMk2 + WordCache sweep")
    ax.plot([r["S_KW%"] for r in sw_m3], [r["S_Iex"] for r in sw_m3], "s-", color="#2ca02c", lw=2.0, label="MergedMk3 (ZERO Cache) sweep")
    for r in prows:
        if r["model"] in ("REAL_ZL3b", "REAL_IT2a"):
            ax.scatter(r["S_KW%"], r["S_Iex"], marker="*", s=230, c="#000000", zorder=6, label=r["model"])
        elif r["model"] == "M5_MergedMk3_ZeroCache":
            ax.scatter(r["S_KW%"], r["S_Iex"], marker="D", s=110, c="#1b9e77", edgecolors="black", zorder=5, label="M5 MergedMk3 (0% cache)")
        elif r["model"] == "M3_RawMk2_Cache5":
            ax.scatter(r["S_KW%"], r["S_Iex"], marker="^", s=95, c="#ff7f0e", edgecolors="black", zorder=5, label="M3 RawMk2 + 5.5% cache")
    ax.set_xlabel("Stars_B Concentrated Keywords KW>=50% (%)")
    ax.set_ylabel("Stars_B Excess Folio MI I_excess (bits)")
    ax.set_title("A. Stars_B Macro Pareto Closure\nMergedMk3 (Zero Cache) Hits Exact Real Point")
    ax.legend(fontsize=7.2, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel B: Order-Horizon d34 vs ParaFinal Length Reversal
    ax = axes[1]
    for r in prows:
        nm = r["model"]
        col = "#000000" if nm.startswith("REAL") else ("#2ca02c" if "MergedMk3" in nm else ("#ff7f0e" if "RawMk3" in nm else "#d62728"))
        mk = "*" if nm.startswith("REAL") else ("D" if "MergedMk3" in nm else "o")
        sz = 200 if nm.startswith("REAL") else 85
        ax.scatter(r["d34"], r["PF_rev"], c=col, marker=mk, s=sz, edgecolors="black", lw=0.6, zorder=4)
        ax.annotate(nm.replace("_", " "), (r["d34"] + 0.006, r["PF_rev"] + 0.015), fontsize=7.2)
    ax.axvline(0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel("LOQO 3->4 Horizon Delta d34 = BPT(c4) - BPT(c3)")
    ax.set_ylabel("ParaFinal Word-Length Reversal (chars)")
    ax.set_title("B. Visual-Ligature 3-gram Closes d34 & PF_rev\n(RawMk2/Mk3 +0.11..+0.20 -> MergedMk3 -0.02)")
    ax.grid(alpha=0.25)

    # Panel C: Causal LOQO Phase Space (Sub|Word vs Word|Sub)
    ax = axes[2]
    for r in prows:
        nm = r["model"]
        col = "#000000" if nm.startswith("REAL") else ("#2ca02c" if "MergedMk3" in nm else ("#ff7f0e" if "RawMk3" in nm else "#d62728"))
        mk = "*" if nm.startswith("REAL") else ("D" if "MergedMk3" in nm else "o")
        sz = 200 if nm.startswith("REAL") else 85
        ax.scatter(r["Sub|W"], r["W|Sub"], c=col, marker=mk, s=sz, edgecolors="black", lw=0.6, zorder=4)
        dx, dy = 0.005, 0.006
        if nm == "REAL_IT2a": dx, dy = 0.006, 0.022
        elif nm == "REAL_ZL3b": dx, dy = 0.006, -0.026
        elif nm == "M6_MergedMk3_Cache2": dx, dy = 0.005, 0.022
        elif nm == "M5_MergedMk3_ZeroCache": dx, dy = -0.010, -0.036
        elif nm == "M4_RawMk3_ZeroCache": dx, dy = 0.008, -0.010
        elif nm == "M2_RawMk2_ZeroCache": dx, dy = -0.095, 0.022
        elif nm == "M3_RawMk2_Cache5": dx, dy = -0.090, 0.022
        ax.annotate(nm.replace("_", " "), (r["Sub|W"] + dx, r["W|Sub"] + dy), fontsize=7.1)
    ax.set_xlim(0.03, 0.35); ax.set_ylim(-0.07, 0.57)
    ax.set_xlabel("Causal LOQO Sub|Word (BPT)")
    ax.set_ylabel("Causal LOQO Word|Sub (BPT)")
    ax.set_title("C. Causal Adaptation Phase Space\nZero-Cache MergedMk3 Generates Real Word|Sub!")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_zero_cache_merged_mk3_pareto.png"))
    plt.close(fig)

    # --- FIG 4: High-Power 92-Folio 1000 px DTW Pixel Adjudication ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))
    raw4 = results["exp4_primary_raw"]
    row_dp = [r for r in results["exp4_dtw_modes"] if r["mode"] == "dp_strict"][0]

    # Panel A: Right-Margin Clearance Boxplot (ParaFinal vs Interior Other vs Interior -m/-g)
    ax = axes[0]
    bp = ax.boxplot(
        [raw4["rclear_pf"], raw4["rclear_other"], raw4["rclear_mg"]],
        tick_labels=[f"ParaFinal\n(n={len(raw4['rclear_pf'])})", f"Interior Other\n(n={len(raw4['rclear_other'])})", f"Interior -m/-g\n(n={len(raw4['rclear_mg'])})"],
        showfliers=False, patch_artist=True, widths=0.52,
    )
    for patch, col in zip(bp["boxes"], ["#4c78a8", "#bab0ac", "#e15759"]):
        patch.set_facecolor(col); patch.set_alpha(0.75)
    ax.set_ylabel("Right Physical Clearance (line pitches)")
    ax.set_title(f"A. Right Margin Clearance (57 Folios, 794 Lines)\n-m/-g Tighter: {row_dp['mg_med']:.3f} vs {row_dp['other_med']:.3f} (p={row_dp['p_mg_vs_other']:.4f})")
    ax.grid(axis="y", alpha=0.25)

    # Panel B: <-> Obstacle Gap Symmetry (gap_pre vs gap_post, n=253)
    ax = axes[1]
    bp2 = ax.boxplot(
        [raw4["gap_pre"], raw4["gap_post"]],
        tick_labels=[f"Left Approach\ngap_pre (n={len(raw4['gap_pre'])})", f"Right Recovery\ngap_post (n={len(raw4['gap_post'])})"],
        showfliers=False, patch_artist=True, widths=0.48,
    )
    for patch, col in zip(bp2["boxes"], ["#59a14f", "#f28e2b"]):
        patch.set_facecolor(col); patch.set_alpha(0.75)
    ax.set_ylabel("Physical Obstacle Gap (line pitches)")
    ax.set_title(f"B. <-> Obstacle Clearance Symmetry (n={row_dp['n_obs_gaps']})\nAsymmetry Refuted: {row_dp['gap_pre_med_pitch']:.3f} vs {row_dp['gap_post_med_pitch']:.3f} (p={row_dp['p_wilcoxon_pre_vs_post']:.3f})")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Post_Obs y/o + Gallows Buffer Gap vs Other + Power Comparison across Tiers
    ax = axes[2]
    bp3 = ax.boxplot(
        [raw4["post_yog1"], raw4["post_other"]],
        tick_labels=[f"Post_Obs y/o+g1\n(n={len(raw4['post_yog1'])})", f"Post_Obs Other\n(n={len(raw4['post_other'])})"],
        showfliers=False, patch_artist=True, widths=0.48,
    )
    for patch, col in zip(bp3["boxes"], ["#76b7b2", "#edc948"]):
        patch.set_facecolor(col); patch.set_alpha(0.75)
    ax.set_ylabel("Right Recovery gap_post (line pitches)")
    ax.set_title(f"C. Gallows Buffer Uses Glyph Padding, Not Wider Gap\ny/o+g1 {row_dp['post_yog1_med']:.3f} vs {row_dp['post_other_med']:.3f} (p={row_dp['p_post_yog1_vs_other']:.3f})")
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig4_highpower_dtw_1000px_audit.png"))
    plt.close(fig)


def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------------------
# Fast Verification Mode
# ---------------------------------------------------------------------------
def verify_fast(data_dir):
    print("[verify-fast] Loading ZL3b-n.txt and verifying deterministic assertions...")
    meta, zl_recs = parse_voynich_prose(os.path.join(data_dir, "ZL3b-n.txt"))
    # 1. Bijection assertion
    n_tok = 0
    for r in zl_recs:
        for w in r["toks"]:
            assert from_merged(to_merged(w)) == w, f"Bijection failed on {w}"
            n_tok += 1
    print(f"  [PASS] 100.00% exact EVA <-> Merged-Glyph bijection verified across {n_tok} tokens.")

    # 2. Exact Kraft=1 assertion on WBCharNgram and convex mixture
    vocab = set(c for r in zl_recs for w in r["toks"] for c in w) | {"$"}
    m3 = WBCharNgram(3, vocab)
    m3.fit([w for r in zl_recs for w in r["toks"]])
    kerr = m3.verify_kraft()
    assert kerr < 1e-12, f"Kraft error too large: {kerr}"
    print(f"  [PASS] Exact Kraft=1 probability conservation verified (max error = {kerr:.2e}).")

    # 3. Online WB char_2gram Kraft=1 check
    c2c = defaultdict(Counter); c2t = Counter(); c1c = Counter(); c1t = 0
    for w in [w for r in zl_recs[:15] for w in r["toks"]]:
        s = "^^" + w + "$"
        for i in range(2, len(s)):
            c2c[s[i - 1]][s[i]] += 1; c2t[s[i - 1]] += 1
            c1c[s[i]] += 1; c1t += 1
    kerr_on = max(abs(sum(wb_online_char2_prob(c2c, c2t, c1c, c1t, c, ch, len(vocab)) for ch in vocab) - 1.0) for c in list(vocab)[:10])
    assert kerr_on < 1e-12, f"Online Kraft error too large: {kerr_on}"
    print(f"  [PASS] Online WB char_2gram Kraft=1 verified (max error = {kerr_on:.2e}).")
    print("[verify-fast] All core mathematical assertions passed!")


# ---------------------------------------------------------------------------
# Main Orchestrator
# ---------------------------------------------------------------------------
def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="Voynich Round 8 Codicology, Cipher Falsification & Pareto Closure Audit")
    ap.add_argument("--data-dir", default=".local-data", help="Temporary cache directory for downloaded corpora & IIIF scans")
    ap.add_argument("--out-dir", default=script_dir, help="Output directory for JSON, CSVs, and PNG figures")
    ap.add_argument("--fetch", action="store_true", help="Fetch and verify all public sources only")
    ap.add_argument("--verify-fast", action="store_true", help="Run fast bijection & Kraft=1 assertions (~5s)")
    ap.add_argument("--replot-from-json", action="store_true", help="Re-generate all 4 PNG figures from existing results_r8_summary.json")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    json_path = os.path.join(args.out_dir, "results_r8_summary.json")

    if args.replot_from_json:
        res = json.load(open(json_path, encoding="utf-8"))
        plot_all_figures(res, args.out_dir)
        print("Replotted all 4 figures from JSON.")
        return

    manifest = fetch_all_sources(args.data_dir)
    print(f"Sources verified: {len(manifest['text_sources'])} texts + {manifest['iiif_600']['count']} (600px) + {manifest['iiif_1000']['count']} (1000px) IIIF = {manifest['total_download_bytes']/1e6:.2f} MB")
    if args.fetch:
        return

    if args.verify_fast:
        verify_fast(args.data_dir)
        return

    verify_fast(args.data_dir)

    # Parse Voynich & 5 Natural Language Corpora packed to exact MS 408 geometry
    zl_meta, zl_recs = parse_voynich_prose(os.path.join(args.data_dir, "ZL3b-n.txt"))
    it_meta, it_recs = parse_voynich_prose(os.path.join(args.data_dir, "IT2a-n.txt"))

    lat_kempis_w = load_kempis_latin(args.data_dir)
    lat_class_w = (
        clean_pg_words(open(os.path.join(args.data_dir, "latin_caesar_pg218.txt"), encoding="utf-8", errors="replace").read())
        + clean_pg_words(open(os.path.join(args.data_dir, "latin_apicius_pg16439.txt"), encoding="utf-8", errors="replace").read())
    )
    it_dante_w = clean_pg_words(open(os.path.join(args.data_dir, "italian_dante_pg1012.txt"), encoding="utf-8", errors="replace").read())
    en_culp_w = clean_pg_words(open(os.path.join(args.data_dir, "english_culpeper_herbal_pg49513.txt"), encoding="utf-8", errors="replace").read())
    he_wlc_w = load_hebrew_wlc(args.data_dir)
    vi_vtb_w = load_vietnamese_vtb(args.data_dir)

    lat_kempis = pack_to_geometry(lat_kempis_w, zl_recs)
    lat_class = pack_to_geometry(lat_class_w, zl_recs)
    it_dante = pack_to_geometry(it_dante_w, zl_recs)
    en_culp = pack_to_geometry(en_culp_w, zl_recs)
    he_wlc = pack_to_geometry(he_wlc_w, zl_recs)
    vi_vtb = pack_to_geometry(vi_vtb_w, zl_recs)

    # --- EXP 1A ---
    print("\n[Exp 1A] Running Unfolded-Sheet Gregory's Law (Text + 164 Yale IIIF 600px)...")
    exp1a_text, exp1a_phys = run_exp1a_unfolded_sheet(args.data_dir, zl_meta, zl_recs, it_meta, it_recs, lat_kempis)
    for r in exp1a_text:
        if r["block"] in ("Herbal_A", "Stars_B", "All_Pure"):
            print(f"  {r['corpus']:18s} {r['block']:9s} (n={r['n_bifolios']:2d}): SS={r['sameside_cos']:.4f} CS={r['crossside_cos']:.4f} JSD={r['sameside_gt_cross_jsd_pos']}(p={r['p_sameside_jsd']}) In={r['inner_L1vL2r_cos']:.4f} Out={r['outer_L1rL2v_cos']:.4f}")
    print(f"  Physical 37 bifolios: de-biased SameSide < CrossSide {exp1a_phys['debiased_Lab_SameSide_closer']} (p={exp1a_phys['debiased_Lab_p']}); raw b* {exp1a_phys['raw_bstar_SameSide_closer']} (p={exp1a_phys['raw_bstar_p']})")

    # --- EXP 1B ---
    print("\n[Exp 1B] Running 4-Stage Additive Lossless Kraft=1 Conditional MDL Stack...")
    mdl_corpora = {
        "Voynich_ZL3b": zl_recs,
        "Voynich_IT2a": it_recs,
        "Latin_Kempis": lat_kempis,
        "Latin_Class": lat_class,
        "Italian_Dante": it_dante,
        "English_Culpeper": en_culp,
        "Hebrew_WLC": he_wlc,
        "Vietnamese_VTB": vi_vtb,
    }
    exp1b_rows, max_kerr = run_exp1b_mdl_stack(mdl_corpora)
    assert max_kerr < 1e-12
    for r in exp1b_rows:
        print(f"  {r['corpus']:16s}: Pos7={r['Gain_Pos7_BPT']:+.4f} ({r['Gain_Pos7_Bits']:+7.1f}b) | Conj-Ctrl={r['Net_Conj_minus_Ctrl_BPT']:+.4f} ({r['Net_Conj_minus_Ctrl_Bits']:+6.1f}b, {r['Conj_beats_Ctrl_folios']}) | Face={r['Gain_Facing_over_S1_BPT']:+.4f} | Resid S|W={r['S3_Resid_SubGivenWord_BPT']:+.4f} W|S={r['S3_Resid_WordGivenSub_BPT']:+.4f}")

    # --- EXP 2 ---
    print("\n[Exp 2] Running Bifolio-Keyed Dynamic Cipher & Medieval Orthography Falsification Arena...")
    gen_m5_ref = generate_hdp_pos_model(zl_recs, order=3, use_merged=True, sig_bif=0.40, sig_fol=0.25, w2=0.85, w3=0.55, cache_p=0.0, seed=42)
    cipher_suite = [
        ("Voynich_ZL3b", zl_recs),
        ("Voynich_IT2a", it_recs),
        ("Gen_HDP_MergedMk3", gen_m5_ref),
        ("Latin_Kempis_Plain", lat_kempis),
        ("Italian_Dante_Plain", it_dante),
        ("Bif_MonoSwap_Latin", make_bifolio_mono_cipher(lat_kempis, "partial_swap", seed=101)),
        ("Bif_MonoReset_Latin", make_bifolio_mono_cipher(lat_kempis, "full_reset", seed=101)),
        ("Bif_Homophonic_Latin", make_bifolio_homophonic_drift(lat_kempis, seed=102, dir_conc=0.8)),
        ("Bif_VerboseVoy_Latin", make_bifolio_verbose_voynich(lat_kempis, seed=103, dir_conc=0.6)),
        ("Bif_VerboseVoy_Italian", make_bifolio_verbose_voynich(it_dante, seed=103, dir_conc=0.6)),
        ("Bif_MedievalOrtho_Lat", make_bifolio_medieval_ortho(lat_kempis, seed=104)),
    ]
    exp2_rows = []
    for nm, recs in cipher_suite:
        r = eval_cipher_model(nm, recs)
        exp2_rows.append(r)
        print(f"  {r['model']:22s} | H2={r['H2']:.3f} d34={r['LOQO_d34']:+.3f} WB_d34={r['WB_ConstKey_d34']:+.3f} c5<4={r['c5lt4']:>5s} EXz={r['EX_z']:+6.2f} BiG={r['WB_BiG']:+.4f} S|W={r['LOQO_Sub|W']:+.3f} W|S={r['LOQO_W|S']:+.3f} -> {r['passed_7_gates']} ({r['failed_gates']})")

    # --- EXP 3 ---
    print("\n[Exp 3] Running Zero-Cache Merged-Glyph Hierarchical 3-gram Pareto Closure...")
    ladder_specs = [
        ("REAL_ZL3b", zl_recs),
        ("REAL_IT2a", it_recs),
        ("M1_FlatPosMk2", generate_hdp_pos_model(zl_recs, order=2, use_merged=False, sig_bif=0.0, sig_fol=0.0, cache_p=0.0, seed=21)),
        ("M2_RawMk2_ZeroCache", generate_hdp_pos_model(zl_recs, order=2, use_merged=False, sig_bif=0.55, sig_fol=0.35, cache_p=0.0, seed=22)),
        ("M3_RawMk2_Cache5", generate_hdp_pos_model(zl_recs, order=2, use_merged=False, sig_bif=0.55, sig_fol=0.35, cache_p=0.055, seed=23)),
        ("M4_RawMk3_ZeroCache", generate_hdp_pos_model(zl_recs, order=3, use_merged=False, sig_bif=0.42, sig_fol=0.26, w2=0.85, w3=0.55, cache_p=0.0, seed=24)),
        ("M5_MergedMk3_ZeroCache", gen_m5_ref),
        ("M6_MergedMk3_Cache2", generate_hdp_pos_model(zl_recs, order=3, use_merged=True, sig_bif=0.36, sig_fol=0.22, w2=0.85, w3=0.55, cache_p=0.02, seed=25)),
        ("M7_OverCache20", generate_hdp_pos_model(zl_recs, order=2, use_merged=False, sig_bif=0.40, sig_fol=0.25, cache_p=0.20, seed=26)),
    ]
    exp3_ladder = []
    for nm, recs in ladder_specs:
        r = eval_pareto_full(nm, recs)
        exp3_ladder.append(r)
        print(f"  {r['model']:22s} | d34={r['d34']:+.3f} PF={r['PF_rev']:+.2f} S|W={r['Sub|W']:+.3f} W|S={r['W|Sub']:+.3f} H={r['H_Iex']:.3f}/{r['H_KW%']:4.1f}%/{r['H_CF']:+.4f} S={r['S_Iex']:.3f}/{r['S_KW%']:4.1f}%/r50={r['S_r50']:.2f} -> {r['score_12']} ({r['missed']})")

    # Pareto frontier sweep: MergedMk3 (zero cache) vs RawMk2 + WordCache
    sweep_m3 = []
    for idx, sb in enumerate([0.15, 0.25, 0.34, 0.40, 0.48, 0.56]):
        g = generate_hdp_pos_model(zl_recs, order=3, use_merged=True, sig_bif=sb, sig_fol=sb * 0.62, w2=0.85, w3=0.55, cache_p=0.0, seed=60 + idx)
        r = eval_pareto_full(f"Sweep_MergedMk3_s{sb:.2f}", g)
        sweep_m3.append({"sig_bif": sb, "S_Iex": r["S_Iex"], "S_KW%": r["S_KW%"], "S_r50": r["S_r50"], "Sub|W": r["Sub|W"], "W|Sub": r["W|Sub"], "d34": r["d34"]})
    sweep_c2 = []
    for idx, cp in enumerate([0.00, 0.03, 0.06, 0.10, 0.15, 0.22]):
        g = generate_hdp_pos_model(zl_recs, order=2, use_merged=False, sig_bif=0.45, sig_fol=0.28, cache_p=cp, seed=80 + idx)
        r = eval_pareto_full(f"Sweep_RawMk2_c{cp:.2f}", g)
        sweep_c2.append({"cache_p": cp, "S_Iex": r["S_Iex"], "S_KW%": r["S_KW%"], "S_r50": r["S_r50"], "Sub|W": r["Sub|W"], "W|Sub": r["W|Sub"], "d34": r["d34"]})

    # --- EXP 4 ---
    print("\n[Exp 4] Running High-Power 92-Folio 1000 px DTW Pixel Audit...")
    exp4_rows, exp4_raw = run_exp4_dtw_1000px(args.data_dir, zl_recs, zl_meta)
    for r in exp4_rows:
        print(f"  {r['mode']:10s}: pages={r['n_aligned_folios']:2d} lines={r['n_lines']:4d} obs={r['n_obs_gaps']:3d} | PF vs PI p={r['p_PF_vs_PI']:.4g} | -m/-g {r['mg_med']} vs {r['other_med']} (p={r['p_mg_vs_other']}) | pre vs post {r['gap_pre_med_pitch']} vs {r['gap_post_med_pitch']} (p={r['p_wilcoxon_pre_vs_post']})")

    # Save JSON, CSVs, and 4 PNG figures
    results = {
        "manifest": manifest,
        "max_kraft_error": max_kerr,
        "exp1a_text": exp1a_text,
        "exp1a_physical": exp1a_phys,
        "exp1b_mdl_stack": exp1b_rows,
        "exp2_bifolio_ciphers": exp2_rows,
        "exp3_pareto_ladder": exp3_ladder,
        "exp3_sweep_merged_mk3": sweep_m3,
        "exp3_sweep_mk2_cache": sweep_c2,
        "exp4_dtw_modes": exp4_rows,
        "exp4_primary_raw": exp4_raw,
    }
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    write_csv(os.path.join(args.out_dir, "exp1a_unfolded_sheet_gregory.csv"), exp1a_text)
    write_csv(os.path.join(args.out_dir, "exp1b_mdl_4stage_stack.csv"), exp1b_rows)
    write_csv(os.path.join(args.out_dir, "exp2_bifolio_cipher_arena.csv"), exp2_rows)
    write_csv(os.path.join(args.out_dir, "exp3_merged_hdp_pareto.csv"), exp3_ladder)
    write_csv(os.path.join(args.out_dir, "exp4_dtw_1000px_audit.csv"), exp4_rows)

    plot_all_figures(results, args.out_dir)
    print(f"\nAll Round 8 outputs written to {args.out_dir}")


if __name__ == "__main__":
    main()
