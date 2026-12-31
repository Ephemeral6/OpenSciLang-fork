#!/usr/bin/env python3
"""
Voynich Manuscript Round 6 Codicological, Cross-Modal & Generative Boundary Audit
=================================================================================
Reproducible benchmark directly extending 20261231-050944-kdz88ht7ww-coder-8841:

  Exp 1A : Physical Codicological Geometry of Lexical Similarity (Conjoint Bifolio
           Sheet vs Open-Book Facing Spread vs Same-Leaf Recto-Verso) across ZL3b,
           IT2a (Herbal_A, Balneo_B, Stars_B) and packed Natural Language controls
           (Latin, 14c Italian, 17c English Herbal), plus exact hierarchical
           Between-Bifolio vs Within-Bifolio conditional excess MI decomposition.
  Exp 1B : Illustration Label (L/R/C) <-> Host Folio Paragraph (P) Alignment across
           Pharma (overall & within single quires Q=O, Q=S), Balneo, Astro, Cosmo
           in ZL3b & IT2a, demonstrating subword-style match without whole-word match.
  Exp 1C : Strict 18-Quire Causal LOQO Folio Adaptation (exact Kraft=1 mixture):
           decomposing Online Subword (char_2gram) Drift vs Online Whole-Word Cache
           across Voynich (ZL3b, IT2a, Herbal_A, Balneo_B, Stars_B) vs 5 Natural
           Languages (Latin, 14c Italian, 17c English Herbal, Classical Hebrew Abjad,
           Vietnamese syllable-spaced).
  Exp 2  : Deconfounded Cross-Modal Plant Image-Text Alignment across 119 Herbal
           Yale Beinecke IIIF scans (600 px), separating Pigment Color (V_color),
           Color-Invariant Plant Morphology (V_shape), Layout Crowding (V_layout),
           and Parchment Background Negative Control (V_bg_ctrl) across 3 hierarchical
           control tiers (All Herbal -> Pure Herbal_A -> Within-Quire Stratified Perm
           + Layout Residualization), exposing the parchment-quire confounding trap.
  Exp 3  : High-Resolution (1200 px) Line-by-Line Pixel-to-IVTFF Physical Margin &
           <-> Obstacle Gap Audit across 60 Herbal Yale IIIF folios (strict exact
           1-to-1 line count QC -> 28 folios, 354 paragraph lines, 154 verified
           obstacle gaps).
  Exp 4  : Minimal Zero-Syntax Hierarchical Bifolio-Subword + Light-Folio-Cache
           Generative Pareto Frontier (M1..M4 + M4_Hier2Tier) benchmarked jointly on
           local fingerprints, causal LOQO adaptation (Sub|Word & Word|Sub), macro
           folio specificity (I_excess, KW>=50%, r50), and conjoint bifolio geometry.

Usage:
  python voynich_r6_codicology_crossmodal_audit.py --fetch
  python voynich_r6_codicology_crossmodal_audit.py --verify-fast
  python voynich_r6_codicology_crossmodal_audit.py
  python voynich_r6_codicology_crossmodal_audit.py --replot-from-json
"""

import argparse
import csv
import hashlib
import json
import math
import os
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
from scipy.spatial.distance import pdist, squareform
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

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
    os.makedirs(os.path.join(data_dir, "iiif_1200"), exist_ok=True)
    manifest = {}
    for fn, info in TEXT_SOURCES.items():
        sz, sha, _ = fetch_file(info["url"], os.path.join(data_dir, fn))
        manifest[fn] = {"url": info["url"], "bytes": sz, "sha256": sha, "license": info["license"]}

    # Parse ZL3b herbal folios and <-> counts
    meta = {}
    folio_obs = Counter()
    folio_plines = Counter()
    with open(os.path.join(data_dir, "ZL3b-n.txt"), encoding="utf-8", errors="replace") as f:
        for raw in f:
            line = raw.strip()
            mf = re.match(r"^<(f\d+[rv]\d*)>\s*(.*)", line)
            if mf:
                meta[mf.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", mf.group(2)))
                continue
            ml = re.match(r"^<(f\d+[rv]\d*)\.(\d+),([^>]+)>\s+(.*)$", line)
            if ml and len(ml.group(3)) >= 2 and ml.group(3)[1] == "P":
                folio_plines[ml.group(1)] += 1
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

    herbal_fids = sorted([f for f, m in meta.items() if m.get("I") == "H" and f in svc_map])
    top60_fids = [
        f for _, _, f in sorted(
            [(folio_obs[f], folio_plines[f], f) for f in herbal_fids if folio_plines[f] >= 6],
            reverse=True,
        )[:60]
    ]

    def batch_fetch(tag, width, fids_list):
        out_sub = os.path.join(data_dir, f"iiif_{width}")
        meta_out = {}
        jobs = [(f, f"{svc_map[f]}/full/{width},/0/default.jpg", os.path.join(out_sub, f"{f}.jpg")) for f in fids_list]
        fails = []
        with ThreadPoolExecutor(max_workers=8) as ex:
            futs = {ex.submit(fetch_file, u, o): (f, u, o) for f, u, o in jobs}
            for fut in as_completed(futs):
                f, u, o = futs[fut]
                try:
                    sz, sha, _ = fut.result()
                    meta_out[f] = {"url": u, "bytes": sz, "sha256": sha}
                except Exception:
                    fails.append((f, u, o))
        for f, u, o in fails:
            sz, sha, _ = fetch_file(u, o)
            meta_out[f] = {"url": u, "bytes": sz, "sha256": sha}
        tot_b = sum(v["bytes"] for v in meta_out.values())
        digest = hashlib.sha256(json.dumps(meta_out, sort_keys=True).encode("utf-8")).hexdigest()
        return {
            "count": len(meta_out),
            "total_bytes": tot_b,
            "manifest_sha256": digest,
            "sample_f2r_sha256": meta_out.get("f2r", {}).get("sha256", ""),
            "sample_f34r_sha256": meta_out.get("f34r", {}).get("sha256", ""),
            "license": "Yale University Beinecke Library MS 408 Public Domain IIIF",
        }

    manifest["yale_iiif_120_herbal_600px"] = batch_fetch("600", 600, herbal_fids)
    manifest["yale_iiif_60_herbal_1200px"] = batch_fetch("1200", 1200, top60_fids)
    return manifest


# ---------------------------------------------------------------------------
# IVTFF & Natural Language Parsers
# ---------------------------------------------------------------------------
def parse_ivtff(path):
    meta = {}
    order = []
    records = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            mf = re.match(r"^<(f\d+[rv]\d*)>\s*(.*)", line)
            if mf:
                fid = mf.group(1)
                meta[fid] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", mf.group(2)))
                if fid not in order:
                    order.append(fid)
                continue
            ml = re.match(r"^<(f\d+[rv]\d*)\.(\d+),([^>]+)>\s+(.*)$", line)
            if not ml:
                continue
            fid, lno, ltype, body = ml.group(1), int(ml.group(2)), ml.group(3), ml.group(4)
            m = meta.get(fid, {})
            if "Q" not in m:
                continue
            lt = ltype[1] if len(ltype) >= 2 else ltype
            is_para = (lt == "P")
            is_ps = ("<%>" in body) or (ltype[0] in ("@", "*"))
            is_pe = ("<$>" in body) or (ltype[0] == "=")
            bc = re.sub(r"<![^>]*>", "", body)
            bc = re.sub(r"\[[^\]]*\]", lambda x: x.group(0).split(":")[0].lstrip("["), bc)
            bc = bc.replace("{", "").replace("}", "")
            bc = bc.replace("<->", " OBSTACLE ")
            bc = re.sub(r"<[^>]+>", " ", bc).replace(",", ".").replace(" ", ".")
            seq = []
            for p in bc.split("."):
                if not p:
                    continue
                if p == "OBSTACLE":
                    seq.append("<->")
                else:
                    c = re.sub(r"[^a-z]", "", p)
                    if c:
                        seq.append(c)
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
                    role = "ParaFirst_Init" if is_ps else "Line_Final"
                elif wi == 0:
                    role = "ParaFirst_Init" if is_ps else "Line_Init"
                elif wi == nw - 1:
                    role = "ParaFinal_Final" if is_pe else "Line_Final"
                elif no:
                    role = "Pre_Obs"
                elif po:
                    role = "Post_Obs"
                else:
                    role = "Line_Mid"
                w_roles.append((w, role))
            records.append({
                "folio": fid, "lno": lno, "lt": lt, "is_para": is_para,
                "is_ps": is_ps, "is_pe": is_pe, "n_obs": seq.count("<->"),
                "Q": m["Q"], "B": m.get("B", "?"), "L": m.get("L", "?"),
                "H": m.get("H", "?"), "I": m.get("I", "?"),
                "seq": seq, "words": words, "w_roles": w_roles,
            })
    return records, meta, order


def load_gutenberg_tokens(paths):
    toks = []
    for p in paths:
        txt = open(p, encoding="utf-8", errors="replace").read()
        s = txt.find("*** START OF")
        if s != -1:
            txt = txt[txt.find("\n", s) + 1:]
        e = txt.find("*** END OF")
        if e != -1:
            txt = txt[:e]
        toks.extend(re.findall(r"[a-zA-Z]+", txt.lower()))
    return toks


def load_hebrew_wlc(data_dir):
    toks = []
    for fn in ["wlc_Gen.xml", "wlc_Exod.xml", "wlc_Lev.xml", "wlc_Num.xml"]:
        root = ET.parse(os.path.join(data_dir, fn)).getroot()
        for el in root.iter():
            if el.tag.endswith("w") and el.text:
                c = "".join(ch for ch in el.text if "\u05d0" <= ch <= "\u05ea")
                if c:
                    toks.append(c)
    return toks


def load_vietnamese_vtb(data_dir):
    toks = []
    for fn in ["vi_vtb_train.conllu", "vi_vtb_dev.conllu", "vi_vtb_test.conllu"]:
        with open(os.path.join(data_dir, fn), encoding="utf-8") as f:
            for line in f:
                if not line or line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 4 or "-" in cols[0] or "." in cols[0] or cols[3] == "PUNCT":
                    continue
                for sub in cols[1].lower().split():
                    c = "".join(ch for ch in sub if ch.isalpha())
                    if c:
                        toks.append(c)
    return toks


def build_folio_words(records, only_para=True):
    fw = defaultdict(list)
    for r in records:
        if only_para and not r["is_para"]:
            continue
        fw[r["folio"]].extend(r["words"])
    return fw


def pack_nl_to_folio_geom(toks, order, ref_fw):
    out = {}
    pos = 0
    for f in order:
        L = len(ref_fw.get(f, []))
        if L > 0:
            out[f] = toks[pos:pos + L]
            pos += L
    return out


# ---------------------------------------------------------------------------
# Exact Witten-Bell Char N-gram (with Kraft=1 numerical self-check)
# ---------------------------------------------------------------------------
class WBCharNGram:
    def __init__(self, order=3, vocab_chars=None):
        self.order = order
        self.vocab = sorted(set(vocab_chars)) if vocab_chars else []
        self.V = len(self.vocab) + 1  # + '$'
        self.counts = [defaultdict(Counter) for _ in range(order)]
        self.totals = [defaultdict(int) for _ in range(order)]

    def fit(self, words):
        if not self.vocab:
            self.vocab = sorted(set(ch for w in words for ch in w))
            self.V = len(self.vocab) + 1
        for w in words:
            self.update_word(w)

    def update_word(self, w):
        s = "^" * (self.order - 1) + w + "$"
        for i in range(self.order - 1, len(s)):
            ch = s[i]
            for n in range(1, self.order + 1):
                ctx = s[i - n + 1:i] if n > 1 else ""
                self.counts[n - 1][ctx][ch] += 1
                self.totals[n - 1][ctx] += 1

    def prob_char(self, ctx_full, ch):
        p = 1.0 / max(1, self.V)
        for n in range(1, self.order + 1):
            ctx = ctx_full[-(n - 1):] if n > 1 else ""
            tot = self.totals[n - 1].get(ctx, 0)
            if tot > 0:
                ctr = self.counts[n - 1][ctx]
                t = len(ctr)
                lam = tot / (tot + t)
                p = lam * (ctr.get(ch, 0) / tot) + (1.0 - lam) * p
        return max(p, 1e-15)

    def word_prob(self, w):
        s = "^" * (self.order - 1) + w + "$"
        p = 1.0
        for i in range(self.order - 1, len(s)):
            p *= self.prob_char(s[:i], s[i])
        return p

    def word_bits(self, w):
        s = "^" * (self.order - 1) + w + "$"
        b = 0.0
        for i in range(self.order - 1, len(s)):
            b -= math.log2(self.prob_char(s[:i], s[i]))
        return b


def verify_kraft_causal_mixture(base_model, loc_sub_model, vocab_chars):
    """Verify exact Kraft=1 sum over next-character distribution for both base & convex subword mixture."""
    syms = list(vocab_chars) + ["$"]
    max_err = 0.0
    for ctx in ["^^", "^o", "ch", "ai", "qo"]:
        s_base = sum(base_model.prob_char(ctx, ch) for ch in syms)
        s_loc = sum(loc_sub_model.prob_char(ctx, ch) for ch in syms)
        s_mix = sum(0.8 * base_model.prob_char(ctx, ch) + 0.2 * loc_sub_model.prob_char(ctx, ch) for ch in syms)
        max_err = max(max_err, abs(s_base - 1.0), abs(s_loc - 1.0), abs(s_mix - 1.0))
    assert max_err < 1e-12, f"Kraft violation: max_err={max_err}"
    return float(max_err)


# ---------------------------------------------------------------------------
# EXPERIMENT 1A: Physical Codicological Geometry & Within-Bifolio MI Decomposition
# ---------------------------------------------------------------------------
def run_exp1a_codicology(zl_fw, zl_meta, zl_order, it_fw, it_meta, it_order, nl_corpora):
    def analyze_block(label, fw, meta, fids):
        N = len(fids)
        df = Counter()
        for f in fids:
            for w in set(fw[f]):
                df[w] += 1
        tvecs, cvecs = {}, {}
        for f in fids:
            c = Counter(fw[f])
            v = {w: (1.0 + math.log(cnt)) * math.log((N + 1) / (df[w] + 1)) for w, cnt in c.items()}
            nm = math.sqrt(sum(x * x for x in v.values())) + 1e-12
            tvecs[f] = {w: x / nm for w, x in v.items()}
            cc = Counter()
            for w in fw[f]:
                s = "^" + w + "$"
                for k in range(len(s) - 1):
                    cc[s[k:k + 2]] += 1
            nc = math.sqrt(sum(x * x for x in cc.values())) + 1e-12
            cvecs[f] = {k: x / nc for k, x in cc.items()}

        def cos(a, b):
            if len(a) > len(b):
                a, b = b, a
            return sum(v * b.get(k, 0.0) for k, v in a.items())

        def rare_jac(w1, w2):
            s1 = {w for w in w1 if df[w] <= 5}
            s2 = {w for w in w2 if df[w] <= 5}
            return (len(s1 & s2) / len(s1 | s2)) if (s1 and s2) else 0.0

        cats = defaultdict(list)
        for i in range(N):
            for j in range(i + 1, N):
                f1, f2 = fids[i], fids[j]
                m1, m2 = meta[f1], meta[f2]
                n1 = int(re.match(r"^f(\d+)", f1).group(1))
                n2 = int(re.match(r"^f(\d+)", f2).group(1))
                s1 = "r" if "r" in f1 else "v"
                s2 = "r" if "r" in f2 else "v"
                same_q = (m1["Q"] == m2["Q"])
                same_b = same_q and (m1["B"] == m2["B"])
                same_leaf = (n1 == n2)
                facing = (s1 == "v" and s2 == "r" and n2 == n1 + 1)
                dist = abs(i - j)
                item = (cos(tvecs[f1], tvecs[f2]), cos(cvecs[f1], cvecs[f2]), rare_jac(fw[f1], fw[f2]), dist)
                if same_leaf:
                    cats["RV"].append(item)
                elif facing:
                    cats["Facing"].append(item)
                elif same_b:
                    cats["Conjoint"].append(item)
                elif same_q:
                    cats["SameQ_Other"].append(item)
                else:
                    cats["DiffQ"].append(item)

        def stats_cat(k):
            arr = cats[k]
            if not arr:
                return {"n": 0, "avg_d": 0.0, "tfidf": 0.0, "char2": 0.0, "rare_jac": 0.0}
            return {
                "n": len(arr),
                "avg_d": float(np.mean([x[3] for x in arr])),
                "tfidf": float(np.mean([x[0] for x in arr])),
                "char2": float(np.mean([x[1] for x in arr])),
                "rare_jac": float(np.mean([x[2] for x in arr])),
            }

        ref = cats["SameQ_Other"]
        p_c_conj = float(mannwhitneyu([x[1] for x in cats["Conjoint"]], [x[1] for x in ref]).pvalue)
        p_t_conj = float(mannwhitneyu([x[0] for x in cats["Conjoint"]], [x[0] for x in ref]).pvalue)
        p_r_conj = float(mannwhitneyu([x[2] for x in cats["Conjoint"]], [x[2] for x in ref]).pvalue)
        p_c_face = float(mannwhitneyu([x[1] for x in cats["Facing"]], [x[1] for x in ref]).pvalue)
        p_t_face = float(mannwhitneyu([x[0] for x in cats["Facing"]], [x[0] for x in ref]).pvalue)
        p_c_rv = float(mannwhitneyu([x[1] for x in cats["RV"]], [x[1] for x in ref]).pvalue)
        p_t_rv = float(mannwhitneyu([x[0] for x in cats["RV"]], [x[0] for x in ref]).pvalue)
        p_cvf_c = float(mannwhitneyu([x[1] for x in cats["Conjoint"]], [x[1] for x in cats["Facing"]]).pvalue)
        return {
            "label": label, "n_folios": N,
            "RV": stats_cat("RV"), "Facing": stats_cat("Facing"),
            "Conjoint": stats_cat("Conjoint"), "SameQ_Other": stats_cat("SameQ_Other"),
            "DiffQ": stats_cat("DiffQ"),
            "p_char2_conj_vs_ref": p_c_conj, "p_tfidf_conj_vs_ref": p_t_conj, "p_rare_conj_vs_ref": p_r_conj,
            "p_char2_face_vs_ref": p_c_face, "p_tfidf_face_vs_ref": p_t_face,
            "p_char2_rv_vs_ref": p_c_rv, "p_tfidf_rv_vs_ref": p_t_rv,
            "p_char2_conj_vs_face": p_cvf_c,
            "char2_conj_minus_face": stats_cat("Conjoint")["char2"] - stats_cat("Facing")["char2"],
        }

    rows = []
    block_defs = [
        ("Herbal_A_H1", lambda m: m.get("I") == "H" and m.get("L") == "A" and m.get("H") == "1"),
        ("Balneo_B_QM", lambda m: m.get("I") == "B" and m.get("L") == "B" and m.get("H") == "2"),
        ("Stars_B_QT", lambda m: m.get("I") == "S" and m.get("L") == "B" and m.get("H") == "3"),
    ]
    for bname, filt in block_defs:
        fz = [f for f in zl_order if filt(zl_meta[f]) and len(zl_fw[f]) >= 20]
        fi = [f for f in it_order if filt(it_meta[f]) and len(it_fw[f]) >= 20]
        rows.append(analyze_block(f"ZL3b_{bname}", zl_fw, zl_meta, fz))
        rows.append(analyze_block(f"IT2a_{bname}", it_fw, it_meta, fi))

    fids_ha = [f for f in zl_order if zl_meta[f].get("I") == "H" and zl_meta[f].get("L") == "A" and zl_meta[f].get("H") == "1" and len(zl_fw[f]) >= 20]
    for nl_name in ["Latin_CaesarApicius", "Italian_Dante_14c", "English_Culpeper_Herbal"]:
        rows.append(analyze_block(f"{nl_name}_HerbalA_geom", nl_corpora[nl_name], zl_meta, fids_ha))

    # Exact Conditional Excess MI Decomposition: Between-Bifolio + Within-Bifolio (50 perms)
    rng = np.random.default_rng(42)
    mi_decomp = []
    for bname, filt in block_defs:
        fids = [f for f in zl_order if filt(zl_meta[f]) and len(zl_fw[f]) >= 20]
        tot = sum(len(zl_fw[f]) for f in fids)
        wt = Counter()
        fc = {}
        by_b = defaultdict(list)
        for f in fids:
            c = Counter(zl_fw[f])
            fc[f] = c
            wt.update(c)
            by_b[(zl_meta[f]["Q"], zl_meta[f]["B"])].append(f)

        def calc_I(m):
            I = 0.0
            for f, c in m.items():
                nf = sum(c.values())
                if nf == 0:
                    continue
                pf = nf / tot
                for w, cnt in c.items():
                    I += (cnt / tot) * math.log2((cnt / tot) / ((wt[w] / tot) * pf))
            return I

        I_obs = calc_I(fc)
        all_t = [w for f in fids for w in zl_fw[f]]
        lens = [len(zl_fw[f]) for f in fids]
        null_g, null_wb = [], []
        for _ in range(50):
            sh = list(all_t)
            rng.shuffle(sh)
            mg = {}
            pos = 0
            for f, L in zip(fids, lens):
                mg[f] = Counter(sh[pos:pos + L])
                pos += L
            null_g.append(calc_I(mg))

            mwb = {}
            for bk, bfids in by_b.items():
                bt = [w for f in bfids for w in zl_fw[f]]
                rng.shuffle(bt)
                pos = 0
                for f in bfids:
                    L = len(zl_fw[f])
                    mwb[f] = Counter(bt[pos:pos + L])
                    pos += L
            null_wb.append(calc_I(mwb))

        I_tot_ex = float(I_obs - np.mean(null_g))
        I_wb_ex = float(I_obs - np.mean(null_wb))
        I_bb_ex = float(np.mean(null_wb) - np.mean(null_g))
        z_tot = float(I_tot_ex / (np.std(null_g) + 1e-12))
        z_wb = float(I_wb_ex / (np.std(null_wb) + 1e-12))
        mi_decomp.append({
            "block": bname, "n_folios": len(fids), "n_bifolios": len(by_b), "n_tokens": tot,
            "I_excess_total": I_tot_ex, "z_total": z_tot,
            "I_between_bifolio": I_bb_ex, "between_bifolio_pct": 100.0 * I_bb_ex / max(1e-9, I_tot_ex),
            "I_within_bifolio": I_wb_ex, "within_bifolio_pct": 100.0 * I_wb_ex / max(1e-9, I_tot_ex),
            "z_within_bifolio": z_wb,
        })
    return {"codicology_rows": rows, "mi_decomposition": mi_decomp}


# ---------------------------------------------------------------------------
# EXPERIMENT 1B: Illustration Labels <-> Host Folio Paragraphs Alignment
# ---------------------------------------------------------------------------
def run_exp1b_labels(zl_recs, zl_meta, it_recs, it_meta):
    rng = np.random.default_rng(101)
    out = []
    for tname, recs, meta in [("ZL3b", zl_recs, zl_meta), ("IT2a", it_recs, it_meta)]:
        by_sec = defaultdict(lambda: defaultdict(lambda: {"P": [], "L": []}))
        for r in recs:
            by_sec[r["I"]][r["folio"]]["P" if r["is_para"] else "L"].extend(r["words"])
        tests = [
            ("P", "ALL"), ("P", "O"), ("P", "S"),
            ("B", "ALL"), ("A", "ALL"), ("C", "ALL"),
        ]
        for sec, qfilt in tests:
            fids = sorted([
                f for f, d in by_sec[sec].items()
                if len(d["P"]) >= 15 and len(d["L"]) >= 5 and (qfilt == "ALL" or meta[f]["Q"] == qfilt)
            ])
            if len(fids) < 4:
                continue
            N = len(fids)
            df_p = Counter()
            for f in fids:
                for w in set(by_sec[sec][f]["P"]):
                    df_p[w] += 1
            mat_ex = np.zeros((N, N))
            mat_ra = np.zeros((N, N))
            mat_c2 = np.zeros((N, N))
            for i, fl in enumerate(fids):
                lw = by_sec[sec][fl]["L"]
                c1 = Counter()
                for w in lw:
                    s = "^" + w + "$"
                    for k in range(len(s) - 1):
                        c1[s[k:k + 2]] += 1
                n1 = math.sqrt(sum(v * v for v in c1.values())) + 1e-12
                for j, fp in enumerate(fids):
                    pw = by_sec[sec][fp]["P"]
                    ps = set(pw)
                    rs = {w for w in ps if df_p[w] <= max(2, N // 4)}
                    mat_ex[i, j] = sum(1 for w in lw if w in ps) / len(lw)
                    mat_ra[i, j] = sum(1 for w in lw if w in rs) / len(lw)
                    c2 = Counter()
                    for w in pw:
                        s = "^" + w + "$"
                        for k in range(len(s) - 1):
                            c2[s[k:k + 2]] += 1
                    n2 = math.sqrt(sum(v * v for v in c2.values())) + 1e-12
                    mat_c2[i, j] = sum(v * c2.get(k, 0) for k, v in c1.items()) / (n1 * n2)

            entry = {"transcription": tname, "section": sec, "quire": qfilt, "n_folios": N}
            for mkey, mat in [("exact", mat_ex), ("rare", mat_ra), ("char2", mat_c2)]:
                obs = float(np.mean(np.diag(mat)))
                off = float(np.mean(mat[~np.eye(N, dtype=bool)]))
                nulls = np.array([np.mean(mat[np.arange(N), rng.permutation(N)]) for _ in range(2000)])
                z = float((obs - nulls.mean()) / (nulls.std() + 1e-12))
                pval = float(np.mean(nulls >= obs))
                top1 = float(np.mean(np.argmax(mat, axis=1) == np.arange(N)))
                entry[f"{mkey}_host"] = obs
                entry[f"{mkey}_other"] = off
                entry[f"{mkey}_z"] = z
                entry[f"{mkey}_p"] = pval
                entry[f"{mkey}_top1"] = top1
            out.append(entry)

    # Cross-check: Pharma labels vs Herbal_A folio first words
    pharma_lbls = [w for r in zl_recs if r["I"] == "P" and not r["is_para"] for w in r["words"]]
    pl_set = set(pharma_lbls)
    zl_fw = build_folio_words(zl_recs, True)
    ha_fids = [f for f in zl_meta if zl_meta[f].get("I") == "H" and zl_meta[f].get("L") == "A" and len(zl_fw[f]) >= 20]
    fw_hit = sum(1 for f in ha_fids if zl_fw[f][0] in pl_set) / len(ha_fids)
    all_hit = sum(1 for f in ha_fids for w in zl_fw[f] if w in pl_set) / sum(len(zl_fw[f]) for f in ha_fids)
    return {"label_alignment_rows": out, "pharma_vs_herbalA_first_word_hit": float(fw_hit), "pharma_vs_herbalA_all_hit": float(all_hit), "n_pharma_label_tokens": len(pharma_lbls), "n_pharma_label_types": len(pl_set)}


# ---------------------------------------------------------------------------
# EXPERIMENT 1C: Strict 18-Quire Causal LOQO Folio Adaptation (Kraft=1)
# ---------------------------------------------------------------------------
def run_causal_loqo_adaptation(name, fw, meta, order, eval_fids=None):
    quires = sorted(set(meta[f]["Q"] for f in order if len(fw.get(f, [])) > 0))
    all_chars = sorted(set(ch for f in fw for w in fw[f] for ch in w))
    q_fids = defaultdict(list)
    for f in order:
        if len(fw.get(f, [])) > 0:
            q_fids[meta[f]["Q"]].append(f)
    eval_set = set(eval_fids) if eval_fids else set(f for f in order if len(fw.get(f, [])) > 0)

    lam_sub, kappa_sub = 0.25, 25.0
    lam_w, kappa_w = 0.12, 40.0
    b0 = b1 = b2 = b3 = 0.0
    nt = 0
    kraft_err = 0.0
    per_q = []

    for q in quires:
        tfids = [f for f in q_fids[q] if f in eval_set]
        if not tfids:
            continue
        train_w = [w for oq in quires if oq != q for f in q_fids[oq] for w in fw[f]]
        base = WBCharNGram(order=3, vocab_chars=all_chars)
        base.fit(train_w)
        qb0 = qb1 = qb2 = qb3 = 0.0
        qnt = 0
        for f in tfids:
            ws = fw[f]
            if len(ws) < 10:
                continue
            loc_sub = WBCharNGram(order=2, vocab_chars=all_chars)
            loc_wc = Counter()
            ns = 0
            for w in ws:
                p0 = base.word_prob(w)
                if ns == 0:
                    p1 = p2 = p3 = p0
                else:
                    ws_w = lam_sub * (ns / (ns + kappa_sub))
                    s = "^^" + w + "$"
                    p1 = 1.0
                    for i in range(2, len(s)):
                        p1 *= ((1.0 - ws_w) * base.prob_char(s[:i], s[i]) + ws_w * loc_sub.prob_char(s[:i], s[i]))
                    ww = lam_w * (ns / (ns + kappa_w))
                    pc = loc_wc.get(w, 0) / ns
                    p2 = (1.0 - ww) * p0 + ww * pc
                    p3 = (1.0 - ww) * p1 + ww * pc
                qb0 -= math.log2(max(p0, 1e-30))
                qb1 -= math.log2(max(p1, 1e-30))
                qb2 -= math.log2(max(p2, 1e-30))
                qb3 -= math.log2(max(p3, 1e-30))
                loc_sub.update_word(w)
                loc_wc[w] += 1
                ns += 1
            if kraft_err == 0.0 and ns >= 30:
                kraft_err = verify_kraft_causal_mixture(base, loc_sub, all_chars)
            qnt += len(ws)
        if qnt > 0:
            b0 += qb0; b1 += qb1; b2 += qb2; b3 += qb3; nt += qnt
            per_q.append({
                "Q": q, "n": qnt,
                "d_sub": (qb0 - qb1) / qnt, "d_word": (qb0 - qb2) / qnt,
                "sub_given_word": (qb2 - qb3) / qnt, "word_given_sub": (qb1 - qb3) / qnt,
            })

    d_sub = (b0 - b1) / nt
    d_wc = (b0 - b2) / nt
    d_both = (b0 - b3) / nt
    w_given_s = (b1 - b3) / nt
    s_given_w = (b2 - b3) / nt
    q_sub_pos = sum(1 for x in per_q if x["sub_given_word"] > 0)
    return {
        "corpus": name, "n_tokens": nt, "n_quires": len(per_q),
        "base_bpt": b0 / nt, "gain_subword": d_sub, "gain_wordcache": d_wc,
        "gain_both": d_both, "word_given_sub": w_given_s, "sub_given_word": s_given_w,
        "sub_share_pct": (100.0 * d_sub / d_both) if d_both > 0.01 else float("nan"),
        "quires_sub_given_word_pos": f"{q_sub_pos}/{len(per_q)}",
        "kraft_max_err": kraft_err,
    }


# ---------------------------------------------------------------------------
# EXPERIMENT 2: Deconfounded 119-Folio Plant Image-Text Alignment (600 px IIIF)
# ---------------------------------------------------------------------------
def extract_plant_features(img_path):
    bgr = cv2.imread(img_path)
    if bgr is None:
        return None
    H, W = bgr.shape[:2]
    y0, y1 = int(0.05 * H), int(0.95 * H)
    x0, x1 = int(0.05 * W), int(0.95 * W)
    crop = bgr[y0:y1, x0:x1]
    ch, cw = crop.shape[:2]
    lab = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(crop, cv2.COLOR_BGR2HSV).astype(np.float32)
    gray = cv2.cvtColor(crop, cv2.COLOR_BGR2GRAY).astype(np.float32)

    parch_cand = (gray > np.percentile(gray, 40)) & (hsv[:, :, 1] < 80)
    if parch_cand.sum() < 100:
        parch_cand = np.ones((ch, cw), dtype=bool)
    p_L = np.median(lab[parch_cand, 0])
    p_a = np.median(lab[parch_cand, 1])
    p_b = np.median(lab[parch_cand, 2])
    p_g = np.median(gray[parch_cand])

    chroma_dev = np.sqrt((lab[:, :, 1] - p_a) ** 2 + (lab[:, :, 2] - p_b) ** 2)
    raw_paint = ((chroma_dev > 13.0) & (hsv[:, :, 1] > 38)) | ((chroma_dev > 18.0) & (lab[:, :, 0] < p_L - 8))
    k3 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3, 3))
    k9 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (9, 9))
    paint_mask = cv2.morphologyEx(raw_paint.astype(np.uint8), cv2.MORPH_OPEN, k3)
    paint_mask = cv2.morphologyEx(paint_mask, cv2.MORPH_CLOSE, k9)

    ncc, labels, stats, _ = cv2.connectedComponentsWithStats(paint_mask, connectivity=8)
    clean_plant = np.zeros_like(paint_mask)
    comp_areas = []
    for cid in range(1, ncc):
        area = stats[cid, cv2.CC_STAT_AREA]
        bw, bh = stats[cid, cv2.CC_STAT_WIDTH], stats[cid, cv2.CC_STAT_HEIGHT]
        if area >= 80 and not (bw > 0.9 * cw and bh < 0.08 * ch) and not (bh > 0.9 * ch and bw < 0.08 * cw):
            clean_plant[labels == cid] = 1
            comp_areas.append(area)

    dil_plant = cv2.dilate(clean_plant, k9)
    ink_mask = ((p_g - gray) > 25) & (dil_plant == 0)
    bg_mask = (dil_plant == 0) & ((p_g - gray) < 12) & (chroma_dev < 10)
    total_px = float(ch * cw)
    plant_px = float(clean_plant.sum())

    if plant_px >= 100:
        pm = clean_plant > 0
        hv, sv, vv = hsv[pm, 0], hsv[pm, 1] / 255.0, hsv[pm, 2] / 255.0
        av, bv = lab[pm, 1] - p_a, lab[pm, 2] - p_b
        h_hist, _ = np.histogram(hv, bins=8, range=(0, 180), density=True)
        v_color = [
            float(np.mean((hv < 18) | (hv >= 160))), float(np.mean((hv >= 18) & (hv < 36))),
            float(np.mean((hv >= 36) & (hv < 85))), float(np.mean((hv >= 85) & (hv < 135))),
            float(np.mean((hv >= 135) & (hv < 160))),
            float(np.mean(sv)), float(np.std(sv)), float(np.mean(vv)), float(np.std(vv)),
            float(np.mean(av)), float(np.mean(bv)), *h_hist.tolist(),
        ]
        ys, xs = np.where(pm)
        yn, xn = ys / float(ch), xs / float(cw)
        y_span, x_span = float(yn.max() - yn.min()) + 1e-6, float(xn.max() - xn.min()) + 1e-6
        y_rel = (yn - yn.min()) / y_span
        v_prof, _ = np.histogram(y_rel, bins=5, range=(0.0, 1.0))
        v_prof = (v_prof / max(1.0, float(v_prof.sum()))).tolist()
        w_top = float(np.std(xn[y_rel < 0.33])) if (y_rel < 0.33).sum() > 10 else 0.0
        w_mid = float(np.std(xn[(y_rel >= 0.33) & (y_rel < 0.67)])) if ((y_rel >= 0.33) & (y_rel < 0.67)).sum() > 10 else 0.0
        w_bot = float(np.std(xn[y_rel >= 0.67])) if (y_rel >= 0.67).sum() > 10 else 0.0
        contours, _ = cv2.findContours(clean_plant, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        perim = sum(cv2.arcLength(c, True) for c in contours)
        compactness = (perim * perim) / (4.0 * math.pi * plant_px + 1e-6)
        hull_area = float(cv2.contourArea(cv2.convexHull(np.column_stack([xs, ys]).astype(np.int32)))) + 1e-6
        x_mirror = np.clip(np.round(2 * np.mean(xs) - xs).astype(int), 0, cw - 1)
        sym = float(np.mean(clean_plant[ys, x_mirror] > 0))
        v_shape = [
            float(np.mean(yn)), float(np.mean(xn)), float(np.std(yn)), float(np.std(xn)),
            y_span / x_span, *v_prof, w_top, w_mid, w_bot, (w_top + 0.01) / (w_bot + 0.01),
            math.log1p(compactness), plant_px / hull_area, sym,
            math.log1p(sum(1 for a in comp_areas if a >= 150)),
            float(max(comp_areas) / plant_px) if comp_areas else 0.0,
        ]
        bbox_frac = float(y_span * x_span)
    else:
        v_color, v_shape, bbox_frac = [0.0] * 19, [0.0] * 19, 0.0

    v_layout = [
        plant_px / total_px, bbox_frac, float(ink_mask.sum()) / total_px,
        float(ink_mask[:int(0.35 * ch), :].sum()) / max(1.0, float(ink_mask.sum())),
        float(ink_mask[int(0.65 * ch):, :].sum()) / max(1.0, float(ink_mask.sum())),
    ]
    v_bg = [
        float(np.mean(lab[bg_mask, 0])), float(np.std(lab[bg_mask, 0])),
        float(np.mean(lab[bg_mask, 1])), float(np.std(lab[bg_mask, 1])),
        float(np.mean(lab[bg_mask, 2])), float(np.std(lab[bg_mask, 2])),
    ] if bg_mask.sum() > 500 else [0.0] * 6
    return {"color": v_color, "shape": v_shape, "layout": v_layout, "bg": v_bg, "plant_frac": plant_px / total_px}


def run_exp2_crossmodal(data_dir, zl_fw, zl_meta):
    fids = sorted([
        f for f in zl_meta
        if zl_meta[f].get("I") == "H" and len(zl_fw[f]) >= 20
        and os.path.exists(os.path.join(data_dir, "iiif_600", f"{f}.jpg"))
    ])
    feats = {f: extract_plant_features(os.path.join(data_dir, "iiif_600", f"{f}.jpg")) for f in fids}
    fids = sorted([f for f, v in feats.items() if v is not None])

    # Positive sanity check: Herbal A vs B LOQO ROC-AUC
    y_ab = np.array([1 if zl_meta[f].get("L") == "B" else 0 for f in fids])
    qs_all = [zl_meta[f]["Q"] for f in fids]
    sanity_auc = {}
    for vname in ["color", "shape", "layout", "bg"]:
        X = np.array([feats[f][vname] for f in fids])
        probs = np.zeros(len(fids))
        for q in sorted(set(qs_all)):
            tr = [i for i, qq in enumerate(qs_all) if qq != q]
            te = [i for i, qq in enumerate(qs_all) if qq == q]
            if len(set(y_ab[tr])) < 2:
                continue
            clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=500, class_weight="balanced"))
            clf.fit(X[tr], y_ab[tr])
            probs[te] = clf.predict_proba(X[te])[:, 1]
        sanity_auc[f"V_{vname}"] = float(roc_auc_score(y_ab, probs))

    def build_text_dists(sfids):
        N = len(sfids)
        df = Counter()
        for f in sfids:
            for w in set(zl_fw[f]):
                df[w] += 1

        def tmat(vocab):
            vl = sorted(vocab)
            idx = {w: i for i, w in enumerate(vl)}
            M = np.zeros((N, len(vl)))
            for r, f in enumerate(sfids):
                for w, cnt in Counter(w for w in zl_fw[f] if w in idx).items():
                    M[r, idx[w]] = (1.0 + math.log(cnt)) * math.log((N + 1) / (df[w] + 1))
            return M / (np.linalg.norm(M, axis=1, keepdims=True) + 1e-12)

        all_bg = sorted({("^" + w + "$")[k:k + 2] for f in sfids for w in zl_fw[f] for k in range(len(w) + 1)})
        bi = {b: i for i, b in enumerate(all_bg)}
        M_c2 = np.zeros((N, len(all_bg)))
        for r, f in enumerate(sfids):
            for w in zl_fw[f]:
                s = "^" + w + "$"
                for k in range(len(s) - 1):
                    M_c2[r, bi[s[k:k + 2]]] += 1
        M_c2 /= (np.linalg.norm(M_c2, axis=1, keepdims=True) + 1e-12)
        return {
            "T_AllTFIDF": squareform(pdist(tmat({w for w, c in df.items() if c >= 2}), metric="cosine")),
            "T_RareTopic": squareform(pdist(tmat({w for w, c in df.items() if 2 <= c <= 8}), metric="cosine")),
            "T_FreqFunc": squareform(pdist(tmat({w for w, c in df.items() if c > 8}), metric="cosine")),
            "T_Char2": squareform(pdist(M_c2, metric="cosine")),
        }

    def residualize(X, Z):
        Zs, Xs = StandardScaler().fit_transform(Z), StandardScaler().fit_transform(X)
        return Xs - Ridge(alpha=1.0).fit(Zs, Xs).predict(Zs)

    def mantel(D1, D2, groups=None, n_perm=1000, seed=42):
        rng = np.random.default_rng(seed)
        N = D1.shape[0]
        iu = np.triu_indices(N, k=1)
        v1, v2 = D1[iu], D2[iu]
        ok = np.isfinite(v1) & np.isfinite(v2)
        r_obs = float(spearmanr(v1[ok], v2[ok]).statistic)
        nulls = []
        if groups is None:
            for _ in range(n_perm):
                p = rng.permutation(N)
                nulls.append(spearmanr(v1[ok], D2[np.ix_(p, p)][iu][ok]).statistic)
        else:
            gi = defaultdict(list)
            for idx, g in enumerate(groups):
                gi[g].append(idx)
            for _ in range(n_perm):
                p = np.arange(N)
                for idxs in gi.values():
                    p[idxs] = rng.permutation(idxs)
                nulls.append(spearmanr(v1[ok], D2[np.ix_(p, p)][iu][ok]).statistic)
        nulls = np.array(nulls)
        return r_obs, float((r_obs - nulls.mean()) / (nulls.std() + 1e-12)), float(np.mean(nulls >= r_obs))

    ha_fids = [f for f in fids if zl_meta[f].get("L") == "A" and zl_meta[f].get("H") == "1"]
    tiers = [
        ("Tier0_AllHerbal_AB", fids, None, False),
        ("Tier1_HerbalA_GlobalPerm", ha_fids, None, False),
        ("Tier2_HerbalA_WithinQuire", ha_fids, "Q", False),
        ("Tier2b_HerbalA_WithinQ_NoLayout", ha_fids, "Q", True),
    ]
    mantel_rows = []
    for tname, sfids, gkey, rem_lay in tiers:
        tdists = build_text_dists(sfids)
        Xl = np.array([feats[f]["layout"] for f in sfids])
        grps = [zl_meta[f][gkey] for f in sfids] if gkey else None
        for vkey in ["color", "shape", "layout", "bg"]:
            if rem_lay and vkey == "layout":
                continue
            X = np.array([feats[f][vkey] for f in sfids])
            X = residualize(X, Xl) if rem_lay else StandardScaler().fit_transform(X)
            Dv = squareform(pdist(X, metric="euclidean"))
            row = {"tier": tname, "n_folios": len(sfids), "visual_set": f"V_{vkey}"}
            for tk in ["T_AllTFIDF", "T_RareTopic", "T_FreqFunc", "T_Char2"]:
                r, z, p = mantel(tdists[tk], Dv, groups=grps, n_perm=1000, seed=42)
                row[f"{tk}_r"] = r
                row[f"{tk}_z"] = z
                row[f"{tk}_p"] = p
            mantel_rows.append(row)

    # Visual codicology check inside Herbal_A
    vis_cod = []
    for vkey in ["color", "shape", "bg"]:
        D = squareform(pdist(StandardScaler().fit_transform([feats[f][vkey] for f in ha_fids]), metric="euclidean"))
        cats = defaultdict(list)
        for i in range(len(ha_fids)):
            for j in range(i + 1, len(ha_fids)):
                f1, f2 = ha_fids[i], ha_fids[j]
                m1, m2 = zl_meta[f1], zl_meta[f2]
                n1, n2 = int(re.match(r"^f(\d+)", f1).group(1)), int(re.match(r"^f(\d+)", f2).group(1))
                s1, s2 = ("r" if "r" in f1 else "v"), ("r" if "r" in f2 else "v")
                same_q = (m1["Q"] == m2["Q"])
                same_b = same_q and (m1["B"] == m2["B"])
                if n1 == n2:
                    cats["RV"].append(D[i, j])
                elif s1 == "v" and s2 == "r" and n2 == n1 + 1:
                    cats["Facing"].append(D[i, j])
                elif same_b:
                    cats["Conjoint"].append(D[i, j])
                elif same_q:
                    cats["SameQ"].append(D[i, j])
                else:
                    cats["DiffQ"].append(D[i, j])
        vis_cod.append({
            "visual_set": f"V_{vkey}",
            "RV_dist": float(np.mean(cats["RV"])),
            "Conjoint_dist": float(np.mean(cats["Conjoint"])),
            "Facing_dist": float(np.mean(cats["Facing"])),
            "SameQ_dist": float(np.mean(cats["SameQ"])),
            "DiffQ_dist": float(np.mean(cats["DiffQ"])),
            "p_conj_vs_sameq": float(mannwhitneyu(cats["Conjoint"], cats["SameQ"]).pvalue),
            "p_sameq_vs_diffq": float(mannwhitneyu(cats["SameQ"], cats["DiffQ"]).pvalue),
            "p_rv_vs_sameq": float(mannwhitneyu(cats["RV"], cats["SameQ"]).pvalue),
        })

    return {
        "n_herbal_folios": len(fids),
        "n_herbal_A": len(ha_fids),
        "n_herbal_B": len(fids) - len(ha_fids),
        "sanity_ab_loqo_auc": sanity_auc,
        "mantel_rows": mantel_rows,
        "visual_codicology_herbalA": vis_cod,
    }


# ---------------------------------------------------------------------------
# EXPERIMENT 3: 1200 px Line-by-Line Physical Margin & <-> Obstacle Gap Audit
# ---------------------------------------------------------------------------
def segment_1200px_folio(img_path, fid):
    bgr = cv2.imread(img_path)
    if bgr is None:
        return None
    H, W = bgr.shape[:2]
    is_verso = "v" in fid
    y0, y1 = int(0.05 * H), int(0.95 * H)
    x0 = int((0.10 if is_verso else 0.06) * W)
    x1 = int((0.94 if is_verso else 0.90) * W)
    crop = bgr[y0:y1, x0:x1]
    ch, cw = crop.shape[:2]
    lab = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(crop, cv2.COLOR_BGR2HSV).astype(np.float32)
    gray = cv2.cvtColor(crop, cv2.COLOR_BGR2GRAY).astype(np.float32)

    bg_gray = cv2.GaussianBlur(gray, (0, 0), 27)
    parch_cand = (gray > np.percentile(gray, 45)) & (hsv[:, :, 1] < 80)
    p_a, p_b = np.median(lab[parch_cand, 1]), np.median(lab[parch_cand, 2])
    chroma_dev = np.sqrt((lab[:, :, 1] - p_a) ** 2 + (lab[:, :, 2] - p_b) ** 2)

    raw_paint = ((chroma_dev > 12.0) & (hsv[:, :, 1] > 35)) | ((chroma_dev > 17.0) & (bg_gray - gray > 8))
    k3 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3, 3))
    k9 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (9, 9))
    paint_mask = cv2.morphologyEx(cv2.morphologyEx(raw_paint.astype(np.uint8), cv2.MORPH_OPEN, k3), cv2.MORPH_CLOSE, k9)
    ncc, labels, stats, _ = cv2.connectedComponentsWithStats(paint_mask, connectivity=8)
    clean_paint = np.zeros_like(paint_mask)
    for cid in range(1, ncc):
        if stats[cid, cv2.CC_STAT_AREA] >= 150:
            clean_paint[labels == cid] = 1
    dil_paint = cv2.dilate(clean_paint, k9)

    diff_g = bg_gray - gray
    raw_ink = (diff_g > 27.0).astype(np.uint8)
    soft_ink = (diff_g > 15.0).astype(np.uint8)

    ncc_i, lab_i, st_i, _ = cv2.connectedComponentsWithStats(raw_ink, connectivity=8)
    text_ink = np.zeros_like(raw_ink)
    plant_ink = np.zeros_like(raw_ink)
    glyph_boxes = []
    for cid in range(1, ncc_i):
        area = st_i[cid, cv2.CC_STAT_AREA]
        bw, bh = st_i[cid, cv2.CC_STAT_WIDTH], st_i[cid, cv2.CC_STAT_HEIGHT]
        bx, by = st_i[cid, cv2.CC_STAT_LEFT], st_i[cid, cv2.CC_STAT_TOP]
        if (bx < 8 or bx + bw > cw - 8 or by < 8 or by + bh > ch - 8) and (area > 180 or bw > 0.3 * cw or bh > 0.3 * ch):
            continue
        if by < int(0.05 * ch) and bx > int(0.80 * cw):
            continue
        if area < 20:
            continue
        cm = (lab_i[by:by + bh, bx:bx + bw] == cid)
        pov = float(dil_paint[by:by + bh, bx:bx + bw][cm].mean())
        if bh > 58 or area > 2200 or (pov > 0.28 and (bh > 28 or area > 220)) or pov > 0.58:
            plant_ink[by:by + bh, bx:bx + bw][cm] = 1
        elif 9 <= bh <= 56 and 4 <= bw <= 115 and area <= 1800 and pov < 0.22:
            text_ink[by:by + bh, bx:bx + bw][cm] = 1
            glyph_boxes.append((bx, by, bw, bh, area, by + 0.5 * bh))

    ncc_s, lab_s, st_s, _ = cv2.connectedComponentsWithStats(soft_ink, connectivity=8)
    plant_soft = np.zeros_like(soft_ink)
    for cid in range(1, ncc_s):
        bh, area = st_s[cid, cv2.CC_STAT_HEIGHT], st_s[cid, cv2.CC_STAT_AREA]
        bx, by, bw = st_s[cid, cv2.CC_STAT_LEFT], st_s[cid, cv2.CC_STAT_TOP], st_s[cid, cv2.CC_STAT_WIDTH]
        if bh > 60 or area > 2200:
            plant_soft[by:by + bh, bx:bx + bw][lab_s[by:by + bh, bx:bx + bw] == cid] = 1
    plant_total = np.clip(clean_paint + plant_ink + plant_soft, 0, 1).astype(np.uint8)

    row_gc = np.zeros(ch, dtype=np.float32)
    for (bx, by, bw, bh, area, cy) in glyph_boxes:
        if bh <= 44:
            ym = int(round(cy))
            row_gc[max(0, ym - 4):min(ch, ym + 5)] += 1.0
    h_sm = cv2.GaussianBlur(row_gc.reshape(-1, 1), (1, 11), 2.8).ravel()
    peaks = []
    for y in range(15, ch - 15):
        if h_sm[y] >= 4.0 and h_sm[y] == np.max(h_sm[y - 9:y + 10]):
            if not peaks or (y - peaks[-1]) >= 18:
                peaks.append(y)
            elif h_sm[y] > h_sm[peaks[-1]]:
                peaks[-1] = y

    diffs = [peaks[i + 1] - peaks[i] for i in range(len(peaks) - 1) if 18 <= peaks[i + 1] - peaks[i] <= 65]
    pitch = float(np.median(diffs)) if diffs else 34.0
    half_h = int(round(0.45 * pitch))

    prelim = []
    for py in peaks:
        yt, yb = max(0, py - half_h), min(ch, py + half_h)
        gs = sorted([g for g in glyph_boxes if yt <= g[5] <= yb], key=lambda g: g[0])
        if len(gs) < 4:
            continue
        while len(gs) >= 4 and (gs[1][0] - (gs[0][0] + gs[0][2])) > 2.5 * pitch and gs[0][0] < 35 and gs[0][2] < 25:
            gs.pop(0)
        while len(gs) >= 4 and (gs[-1][0] - (gs[-2][0] + gs[-2][2])) > 2.5 * pitch and (cw - (gs[-1][0] + gs[-1][2])) < 35 and gs[-1][2] < 25:
            gs.pop()
        xl, xr = min(g[0] for g in gs), max(g[0] + g[2] for g in gs)
        prelim.append((yt, yb, py, xl, xr, len(gs), xr - xl, float(np.median([g[3] for g in gs])), gs))

    strong_ys = [b[2] for b in prelim if b[5] >= 9 and b[6] >= 130 and 10 <= b[7] <= 34]
    bands = [
        (yt, yb, py, xl, xr, gs)
        for (yt, yb, py, xl, xr, ng, span, mh, gs) in prelim
        if (ng >= 9 and span >= 130 and 10 <= mh <= 34)
        or (ng >= 4 and span >= 65 and 10 <= mh <= 36 and any(0 < (py - sy) <= 1.55 * pitch for sy in strong_ys))
    ]
    return {"ch": ch, "cw": cw, "pitch": pitch, "plant_total": plant_total, "bands": bands}


def run_exp3_pixel_lines(data_dir, zl_recs, zl_meta):
    flines = defaultdict(list)
    for r in zl_recs:
        if r["is_para"]:
            flines[r["folio"]].append(r)

    dir_1200 = os.path.join(data_dir, "iiif_1200")
    fids_1200 = sorted([f.replace(".jpg", "") for f in os.listdir(dir_1200) if f.endswith(".jpg")])
    matched_folios = []
    margin_rows = []
    obs_rows = []

    for fid in fids_1200:
        seg = segment_1200px_folio(os.path.join(dir_1200, f"{fid}.jpg"), fid)
        iv = flines[fid]
        if seg is None or len(seg["bands"]) != len(iv):
            continue
        matched_folios.append(fid)
        pitch, plant_total, cw = seg["pitch"], seg["plant_total"], seg["cw"]
        int_ends = [seg["bands"][idx][4] for idx, rec in enumerate(iv) if not rec["is_pe"]]
        folio_rmargin = float(np.percentile(int_ends, 90)) if len(int_ends) >= 3 else float(cw * 0.92)

        for (yt, yb, py, xl, xr, gs_s), rec in zip(seg["bands"], iv):
            last_w = rec["words"][-1]
            r_strip = np.where(plant_total[yt:yb, xr:min(cw, xr + int(2.5 * pitch))].sum(axis=0) > 0)[0]
            eff_rlimit = float(xr + r_strip[0]) if (len(r_strip) > 0 and (xr + r_strip[0]) < folio_rmargin) else folio_rmargin
            rclear_norm = (eff_rlimit - xr) / pitch
            margin_rows.append({
                "folio": fid, "L": zl_meta[fid].get("L", "?"), "lno": rec["lno"],
                "is_pe": rec["is_pe"], "last_len": len(last_w), "ends_mg": last_w[-1] in ("m", "g"),
                "rclear_norm": float(rclear_norm),
            })

            if rec["n_obs"] >= 1:
                seq = rec["seq"]
                obs_idx = [k for k, tok in enumerate(seq) if tok == "<->" and 0 < k < len(seq) - 1]
                if not obs_idx:
                    continue
                ivs = []
                for g in gs_s:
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
                if len(obs_idx) == 1 and len(gaps) >= 1:
                    chosen = [max(gaps, key=lambda g: g[0])]
                elif len(gaps) == len(obs_idx):
                    chosen = sorted(gaps, key=lambda g: g[1])
                else:
                    continue
                for oi, (_, x_pre_r, obs_l, obs_r, x_post_l) in zip(obs_idx, chosen):
                    gp_px, gq_px = obs_l - x_pre_r, x_post_l - obs_r
                    if gp_px > 4.5 * pitch or gq_px > 4.5 * pitch:
                        continue
                    pre_w, post_w = seq[oi - 1], seq[oi + 1]
                    gset = set("pftk")
                    obs_rows.append({
                        "folio": fid, "L": zl_meta[fid].get("L", "?"), "lno": rec["lno"],
                        "pre_len": len(pre_w), "post_len": len(post_w),
                        "post_yo_g1": (len(post_w) >= 2 and post_w[0] in ("y", "o") and post_w[1] in gset),
                        "gap_pre_px": int(gp_px), "gap_post_px": int(gq_px),
                        "gap_pre_norm": float(gp_px / pitch), "gap_post_norm": float(gq_px / pitch),
                    })

    pi = [r for r in margin_rows if not r["is_pe"]]
    pf = [r for r in margin_rows if r["is_pe"]]
    mg_y = [r["rclear_norm"] for r in pi if r["ends_mg"]]
    mg_n = [r["rclear_norm"] for r in pi if not r["ends_mg"]]
    gp = [r["gap_pre_norm"] for r in obs_rows]
    gq = [r["gap_post_norm"] for r in obs_rows]
    pre_s = [r["gap_pre_norm"] for r in obs_rows if r["pre_len"] <= 3]
    pre_l = [r["gap_pre_norm"] for r in obs_rows if r["pre_len"] >= 5]
    po_yg = [r["gap_post_norm"] for r in obs_rows if r["post_yo_g1"]]
    po_ot = [r["gap_post_norm"] for r in obs_rows if not r["post_yo_g1"]]

    return {
        "n_scanned_1200px": len(fids_1200),
        "n_exact_matched_folios": len(matched_folios),
        "matched_folios": matched_folios,
        "n_matched_lines": len(margin_rows),
        "n_para_interior": len(pi),
        "n_para_final": len(pf),
        "n_verified_obs_gaps": len(obs_rows),
        "rclear_para_interior_med": float(np.median([r["rclear_norm"] for r in pi])),
        "rclear_para_interior_mean": float(np.mean([r["rclear_norm"] for r in pi])),
        "rclear_para_final_med": float(np.median([r["rclear_norm"] for r in pf])),
        "rclear_para_final_mean": float(np.mean([r["rclear_norm"] for r in pf])),
        "p_pi_vs_pf": float(mannwhitneyu([r["rclear_norm"] for r in pi], [r["rclear_norm"] for r in pf]).pvalue),
        "n_mg_yes": len(mg_y), "n_mg_no": len(mg_n),
        "rclear_mg_med": float(np.median(mg_y)), "rclear_mg_mean": float(np.mean(mg_y)),
        "rclear_other_med": float(np.median(mg_n)), "rclear_other_mean": float(np.mean(mg_n)),
        "p_mg_vs_other": float(mannwhitneyu(mg_y, mg_n).pvalue),
        "rho_lastlen_vs_rclear": float(spearmanr([r["last_len"] for r in pi], [r["rclear_norm"] for r in pi]).statistic),
        "p_lastlen_vs_rclear": float(spearmanr([r["last_len"] for r in pi], [r["rclear_norm"] for r in pi]).pvalue),
        "gap_pre_med_norm": float(np.median(gp)), "gap_pre_mean_norm": float(np.mean(gp)),
        "gap_pre_med_px": float(np.median([r["gap_pre_px"] for r in obs_rows])),
        "gap_post_med_norm": float(np.median(gq)), "gap_post_mean_norm": float(np.mean(gq)),
        "gap_post_med_px": float(np.median([r["gap_post_px"] for r in obs_rows])),
        "p_wilcoxon_pre_vs_post": float(wilcoxon(gp, gq).pvalue),
        "n_pre_short": len(pre_s), "gap_pre_short_med": float(np.median(pre_s)), "gap_pre_short_mean": float(np.mean(pre_s)),
        "n_pre_long": len(pre_l), "gap_pre_long_med": float(np.median(pre_l)), "gap_pre_long_mean": float(np.mean(pre_l)),
        "p_pre_short_vs_long": float(mannwhitneyu(pre_s, pre_l).pvalue),
        "n_post_yog1": len(po_yg), "gap_post_yog1_med": float(np.median(po_yg)), "gap_post_yog1_mean": float(np.mean(po_yg)),
        "n_post_other": len(po_ot), "gap_post_other_med": float(np.median(po_ot)), "gap_post_other_mean": float(np.mean(po_ot)),
        "p_post_yog1_vs_other": float(mannwhitneyu(po_yg, po_ot).pvalue),
        "raw_distributions": {
            "rclear_pi_mg": mg_y, "rclear_pi_other": mg_n,
            "rclear_pf": [r["rclear_norm"] for r in pf],
            "gap_pre_norm": gp, "gap_post_norm": gq,
        },
    }


# ---------------------------------------------------------------------------
# EXPERIMENT 4: Minimal Zero-Syntax Hierarchical Bifolio+Folio Generative Ladder
# ---------------------------------------------------------------------------
def build_char2_tables(words):
    trans = defaultdict(Counter)
    for w in words:
        s = "^" + w + "$"
        for i in range(len(s) - 1):
            trans[s[i]][s[i + 1]] += 1
    return trans


def generate_synthetic_corpus(para_recs, mode, seed=42):
    """
    Pure generative zero-syntax, zero-semantics ladder (NO memorization of real folio statistics!):
      M1_FlatPosMk2        : Dialect x 7-role char_2gram + prefix ED=1 drift (no folio/bifolio memory)
      M2_BifSub_Only       : + 1-level Dirichlet Bifolio subword table shift (kappa_bif=45, p_cache=0)
      M3_Hier2Tier_SubOnly : + 2-level Dirichlet Dialect -> Bifolio (kappa_b=55) -> Folio (kappa_f=90) subword drift, p_cache=0
      M4_Hier2Tier_Cache5  : + 2-level Dirichlet subword drift (kappa_b=55, kappa_f=110) + light 5% within-folio word cache
      M5_OverCache22       : Strong 22% folio word cache (demonstrating KW>=50% & W|S overshoot!)
    """
    rng = np.random.default_rng(seed)
    by_L = defaultdict(list)
    by_LR = defaultdict(list)
    for r in para_recs:
        for w, role in r["w_roles"]:
            by_L[r["L"]].append(w)
            by_LR[(r["L"], role)].append(w)
    trans_L = {L: build_char2_tables(ws) for L, ws in by_L.items()}
    trans_LR = {k: build_char2_tables(ws) for k, ws in by_LR.items()}

    # Build hierarchical Dirichlet subword transition shifts (strictly synthetic draws!)
    params = {
        "M1_FlatPosMk2": (None, None, 0.0, 0.0),
        "M2_BifSub_Only": (45.0, None, 0.0, 0.0),
        "M3_Hier2Tier_SubOnly": (55.0, 90.0, 0.0, 0.0),
        "M4_Hier2Tier_Cache5": (55.0, 110.0, 0.055, 0.015),
        "M5_OverCache22": (35.0, None, 0.22, 0.04),
    }
    kb, kf, p_cf, p_cb = params[mode]

    bif_shift = {}
    if kb is not None:
        for bk in sorted(set((r["Q"], r["B"], r["L"]) for r in para_recs)):
            L = bk[2]
            sh = {}
            for ctx, ctr in trans_L[L].items():
                ks = list(ctr.keys())
                pr = np.array([ctr[k] for k in ks], dtype=float)
                pr /= pr.sum()
                draw = rng.dirichlet(np.maximum(0.05, kb * pr))
                sh[ctx] = {k: float(v) for k, v in zip(ks, draw)}
            bif_shift[bk] = sh

    folio_shift = {}
    if kf is not None:
        for fk in sorted(set((r["folio"], r["Q"], r["B"], r["L"]) for r in para_recs)):
            fid, q, b, L = fk
            parent = bif_shift[(q, b, L)]
            sh = {}
            for ctx, pdict in parent.items():
                ks = list(pdict.keys())
                pr = np.array([pdict[k] for k in ks], dtype=float)
                pr /= pr.sum()
                draw = rng.dirichlet(np.maximum(0.05, kf * pr))
                sh[ctx] = {k: float(v) for k, v in zip(ks, draw)}
            folio_shift[fid] = sh

    def sample_w(L, role, fid, bk):
        rt = trans_LR.get((L, role), trans_L[L])
        if fid in folio_shift:
            bt = folio_shift[fid]
        elif bk in bif_shift:
            bt = bif_shift[bk]
        else:
            bt = None
        gl = trans_L[L]
        ctx = "^"
        out = []
        is_bound = role in ("ParaFirst_Init", "Line_Init", "Line_Final", "ParaFinal_Final", "Pre_Obs", "Post_Obs")
        for step in range(13):
            r_ctr = rt.get(ctx, {})
            r_tot = sum(r_ctr.values())
            if bt is not None and ctx in bt:
                b_probs = bt[ctx]
            else:
                g_ctr = gl.get(ctx, {})
                g_tot = max(1, sum(g_ctr.values()))
                b_probs = {k: v / g_tot for k, v in g_ctr.items()}
            keys = sorted(set(r_ctr.keys()) | set(b_probs.keys()))
            if not keys:
                break
            wr = 0.92 if (is_bound and (step == 0 or role in ("Line_Final", "ParaFinal_Final", "Pre_Obs"))) else 0.25
            probs = np.array([
                wr * ((r_ctr.get(k, 0) / r_tot) if r_tot > 0 else b_probs.get(k, 0.0)) + (1.0 - wr) * b_probs.get(k, 0.0)
                for k in keys
            ], dtype=float)
            probs /= probs.sum()
            ch = keys[int(rng.choice(len(keys), p=probs))]
            if ch == "$":
                if len(out) >= 1:
                    break
                continue
            out.append(ch)
            ctx = ch
        return "".join(out) if out else "a"

    pref_chars = ["o", "y", "d", "s", "q", "c", "t", "k", "l", "r"]
    gen_recs = []
    cur_f = None
    f_cache = []
    b_cache = defaultdict(list)

    for r in para_recs:
        fid = r["folio"]
        bk = (r["Q"], r["B"], r["L"])
        if fid != cur_f:
            cur_f = fid
            f_cache = []
        nw, nr = [], []
        for idx, (_, role) in enumerate(r["w_roles"]):
            w = None
            if p_cf > 0 and role == "Line_Mid" and len(f_cache) >= 5:
                pc = p_cf * (len(f_cache) / (len(f_cache) + 35.0))
                if rng.random() < pc:
                    cand = f_cache[int(rng.integers(0, len(f_cache)))]
                    if not nw or cand != nw[-1]:
                        w = cand
            if w is None and p_cb > 0 and role == "Line_Mid" and len(b_cache[bk]) >= 10:
                if rng.random() < p_cb:
                    cand = b_cache[bk][int(rng.integers(0, len(b_cache[bk])))]
                    if not nw or cand != nw[-1]:
                        w = cand
            if w is None and role == "Line_Mid" and idx >= 2 and nw:
                if rng.random() < 0.025 and len(nw[-1]) >= 2:
                    c = pref_chars[int(rng.integers(0, len(pref_chars)))]
                    if c == nw[-1][0]:
                        c = pref_chars[(pref_chars.index(c) + 1) % len(pref_chars)]
                    w = c + nw[-1][1:]
                elif len(nw) >= 2 and rng.random() < 0.008:
                    w = nw[-2]
            if w is None:
                w = sample_w(r["L"], role, fid, bk)
                if nw and w == nw[-1] and rng.random() < 0.6:
                    w = sample_w(r["L"], role, fid, bk)
            nw.append(w)
            nr.append((w, role))
            if role == "Line_Mid":
                f_cache.append(w)
                b_cache[bk].append(w)
        gen_recs.append({**r, "words": nw, "w_roles": nr})
    return gen_recs


def evaluate_pareto_model(name, c_recs, meta, order):
    fw = build_folio_words(c_recs, only_para=True)
    by_q = defaultdict(list)
    for r in c_recs:
        by_q[r["Q"]].extend(r["words"])
    quires = sorted(by_q.keys())
    all_chars = sorted(set(ch for r in c_recs for w in r["words"] for ch in w))

    # LOQO c3/c4/c5 + H2
    b3 = b4 = b5 = 0.0
    c5_lt_c4 = 0
    for q in quires:
        tr = [w for oq in quires if oq != q for w in by_q[oq]]
        te = by_q[q]
        m3 = WBCharNGram(3, all_chars); m3.fit(tr)
        m4 = WBCharNGram(4, all_chars); m4.fit(tr)
        m5 = WBCharNGram(5, all_chars); m5.fit(tr)
        q3 = sum(m3.word_bits(w) for w in te)
        q4 = sum(m4.word_bits(w) for w in te)
        q5 = sum(m5.word_bits(w) for w in te)
        b3 += q3; b4 += q4; b5 += q5
        if q5 < q4:
            c5_lt_c4 += 1
    tot_w = sum(len(by_q[q]) for q in quires)
    d34 = (b4 - b3) / tot_w

    # Causal LOQO subword vs word cache
    loqo_ad = run_causal_loqo_adaptation(name, fw, meta, order)

    # Local JSD_ini, JSD_fin, PF_rev, XL_ratio
    def jsd(c1, c2):
        ks = set(c1) | set(c2)
        t1, t2 = sum(c1.values()) + 1e-12, sum(c2.values()) + 1e-12
        j = 0.0
        for k in ks:
            p, q_ = c1.get(k, 0) / t1, c2.get(k, 0) / t2
            m = 0.5 * (p + q_)
            if p > 0:
                j += 0.5 * p * math.log2(p / m)
            if q_ > 0:
                j += 0.5 * q_ * math.log2(q_ / m)
        return j

    def is_ed1(a, b):
        if a == b or abs(len(a) - len(b)) > 1:
            return False
        if len(a) == len(b):
            return sum(x != y for x, y in zip(a, b)) == 1
        if len(a) > len(b):
            a, b = b, a
        i = j = d = 0
        while i < len(a) and j < len(b):
            if a[i] == b[j]:
                i += 1; j += 1
            else:
                d += 1; j += 1
                if d > 1:
                    return False
        return True

    in_ed1 = in_tot = xl_ed1 = xl_tot = 0
    ini_c, mid_i, fin_c, mid_f = Counter(), Counter(), Counter(), Counter()
    pf_mid, pf_fin = [], []
    prev = None
    for r in c_recs:
        ws = r["words"]
        for i in range(len(ws) - 1):
            in_tot += 1
            if is_ed1(ws[i], ws[i + 1]):
                in_ed1 += 1
        if prev and prev["folio"] == r["folio"] and not prev["is_pe"] and not r["is_ps"]:
            xl_tot += 1
            if is_ed1(prev["words"][-1], ws[0]):
                xl_ed1 += 1
        prev = r
        if len(ws) >= 3:
            ini_c[ws[0][0]] += 1
            fin_c[ws[-1][-1]] += 1
            for w in ws[1:-1]:
                mid_i[w[0]] += 1
                mid_f[w[-1]] += 1
            if r["is_pe"]:
                pf_mid.extend(len(w) for w in ws[1:-1])
                pf_fin.append(len(ws[-1]))

    # Macro residual & bifolio gap in Herbal_A & Stars_B
    rng = np.random.default_rng(7)

    def block_metrics(fids):
        tot = sum(len(fw[f]) for f in fids)
        wt = Counter()
        fc = {}
        for f in fids:
            c = Counter(fw[f])
            fc[f] = c
            wt.update(c)

        def mi(m):
            I = 0.0
            for f, c in m.items():
                nf = sum(c.values())
                if nf == 0:
                    continue
                pf_ = nf / tot
                for w, cnt in c.items():
                    I += (cnt / tot) * math.log2((cnt / tot) / ((wt[w] / tot) * pf_))
            return I

        I_obs = mi(fc)
        all_t = [w for f in fids for w in fw[f]]
        lens = [len(fw[f]) for f in fids]
        nulls = []
        for _ in range(20):
            sh = list(all_t)
            rng.shuffle(sh)
            m = {}
            pos = 0
            for f, L in zip(fids, lens):
                m[f] = Counter(sh[pos:pos + L])
                pos += L
            nulls.append(mi(m))
        I_ex = float(I_obs - np.mean(nulls))
        elig = [w for w, c in wt.items() if c >= 3]
        kw50 = sum(1 for w in elig if max(fc[f].get(w, 0) for f in fids) / wt[w] >= 0.5) / max(1, len(elig))
        hits = tot_p = 0
        for f in fids:
            ws = fw[f]
            for i in range(len(ws) - 50):
                tot_p += 1
                if ws[i] == ws[i + 50]:
                    hits += 1
        base_p = sum(c * (c - 1) for c in wt.values()) / max(1, tot * (tot - 1))
        r50 = (hits / max(1, tot_p)) / max(1e-12, base_p)
        cvecs = {}
        for f in fids:
            cc = Counter()
            for w in fw[f]:
                s = "^" + w + "$"
                for k in range(len(s) - 1):
                    cc[s[k:k + 2]] += 1
            nm = math.sqrt(sum(v * v for v in cc.values())) + 1e-12
            cvecs[f] = {k: v / nm for k, v in cc.items()}
        conj, face = [], []
        for i in range(len(fids)):
            for j in range(i + 1, len(fids)):
                f1, f2 = fids[i], fids[j]
                if meta[f1]["Q"] != meta[f2]["Q"]:
                    continue
                n1, n2 = int(re.match(r"^f(\d+)", f1).group(1)), int(re.match(r"^f(\d+)", f2).group(1))
                s1, s2 = ("r" if "r" in f1 else "v"), ("r" if "r" in f2 else "v")
                if n1 == n2:
                    continue
                sim = sum(v * cvecs[f2].get(k, 0.0) for k, v in cvecs[f1].items())
                if s1 == "v" and s2 == "r" and n2 == n1 + 1:
                    face.append(sim)
                elif meta[f1]["B"] == meta[f2]["B"]:
                    conj.append(sim)
        return I_ex, float(kw50), float(r50), float(np.mean(conj) - np.mean(face))

    fids_ha = [f for f in order if meta[f].get("I") == "H" and meta[f].get("L") == "A" and meta[f].get("H") == "1" and len(fw[f]) >= 20]
    fids_sb = [f for f in order if meta[f].get("I") == "S" and meta[f].get("L") == "B" and meta[f].get("H") == "3" and len(fw[f]) >= 20]
    ha_i, ha_kw, ha_r50, ha_cg = block_metrics(fids_ha)
    sb_i, sb_kw, sb_r50, sb_cg = block_metrics(fids_sb)

    return {
        "model": name,
        "c5_lt_c4": f"{c5_lt_c4}/{len(quires)}",
        "d34_bpt": float(d34),
        "jsd_ini": float(jsd(ini_c, mid_i)),
        "jsd_fin": float(jsd(fin_c, mid_f)),
        "pf_len_rev": float(np.mean(pf_fin) - np.mean(pf_mid)),
        "xl_ed1_ratio": float((in_ed1 / max(1, in_tot)) / max(1e-9, xl_ed1 / max(1, xl_tot))),
        "loqo_sub": loqo_ad["gain_subword"],
        "loqo_wc": loqo_ad["gain_wordcache"],
        "loqo_sub_given_w": loqo_ad["sub_given_word"],
        "loqo_w_given_sub": loqo_ad["word_given_sub"],
        "HA_I_ex": ha_i, "HA_KW50": ha_kw, "HA_r50": ha_r50, "HA_conj_minus_face": ha_cg,
        "SB_I_ex": sb_i, "SB_KW50": sb_kw, "SB_r50": sb_r50, "SB_conj_minus_face": sb_cg,
    }


# ---------------------------------------------------------------------------
# Publication Figures (strictly compact PNGs so total attachments < 1.0 MB)
# ---------------------------------------------------------------------------
def make_figures(results, out_dir):
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})

    # FIG 1: Codicological Bifolio Reversal + Hierarchical MI Decomposition + Pharma Label Dissociation
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), dpi=130)
    # Panel A: Conjoint Bifolio vs Facing Spread Char2 Similarity Gap (Voynich vs Natural Languages)
    ax = axes[0]
    cod = results["exp1a_codicology"]["codicology_rows"]
    sel_labels = [
        ("ZL3b_Herbal_A_H1", "ZL3b\nHerbal A"),
        ("ZL3b_Balneo_B_QM", "ZL3b\nBalneo B"),
        ("ZL3b_Stars_B_QT", "ZL3b\nStars B"),
        ("Latin_CaesarApicius_HerbalA_geom", "Latin\n(packed)"),
        ("Italian_Dante_14c_HerbalA_geom", "14c Italian\n(packed)"),
        ("English_Culpeper_Herbal_HerbalA_geom", "17c Eng.\nHerbal"),
    ]
    cmap = {r["label"]: r for r in cod}
    xs = np.arange(len(sel_labels))
    conj_v = [cmap[k]["Conjoint"]["char2"] - cmap[k]["SameQ_Other"]["char2"] for k, _ in sel_labels]
    face_v = [cmap[k]["Facing"]["char2"] - cmap[k]["SameQ_Other"]["char2"] for k, _ in sel_labels]
    w = 0.36
    ax.bar(xs - w / 2, conj_v, w, label="Conjoint Bifolio (dist 6–10)", color="#1f77b4")
    ax.bar(xs + w / 2, face_v, w, label="Facing Spread (dist 1)", color="#ff7f0e")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for _, lbl in sel_labels], fontsize=8)
    ax.set_ylabel("Excess Char-2gram Cosine vs Same-Quire Ref")
    ax.set_title("A. Physical Bifolio Sheet vs Open Spread")
    ax.legend(fontsize=7.5, loc="upper right")
    ax.grid(axis="y", alpha=0.3)

    # Panel B: Hierarchical MI Decomposition (Between-Bifolio vs Within-Bifolio)
    ax = axes[1]
    mid = results["exp1a_codicology"]["mi_decomposition"]
    bx = np.arange(len(mid))
    bb = [x["I_between_bifolio"] for x in mid]
    wb = [x["I_within_bifolio"] for x in mid]
    ax.bar(bx, bb, 0.55, label="Between-Bifolio Sheet (52–65%)", color="#2ca02c")
    ax.bar(bx, wb, 0.55, bottom=bb, label="Within-Bifolio Residual (+9–13σ)", color="#98df8a")
    for i, x in enumerate(mid):
        ax.text(i, bb[i] / 2, f"{x['between_bifolio_pct']:.0f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=8.5)
        ax.text(i, bb[i] + wb[i] + 0.005, f"Tot={x['I_excess_total']:.3f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(bx)
    ax.set_xticklabels(["Herbal A\n(Scribe 1)", "Balneo B\n(Q=M, S2)", "Stars B\n(Q=T, S3)"])
    ax.set_ylabel("Excess MI I(Word; Folio) [bits]")
    ax.set_title("B. Hierarchical Macro MI Decomposition")
    ax.set_ylim(0, 0.21)
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(axis="y", alpha=0.3)

    # Panel C: Label <-> Host Paragraph z-scores (Whole-Word Exact vs Subword Char2)
    ax = axes[2]
    lrows = [r for r in results["exp1b_labels"]["label_alignment_rows"] if r["transcription"] == "ZL3b" and (r["section"], r["quire"]) in [("P", "ALL"), ("P", "S"), ("P", "O"), ("A", "ALL"), ("C", "ALL"), ("B", "ALL")]]
    lx = np.arange(len(lrows))
    ax.bar(lx - 0.18, [r["exact_z"] for r in lrows], 0.35, label="Exact Whole-Word Match (z)", color="#d62728")
    ax.bar(lx + 0.18, [r["char2_z"] for r in lrows], 0.35, label="Subword Char-2gram Style (z)", color="#1f77b4")
    ax.axhline(1.96, color="gray", ls="--", lw=0.9, label="p=0.025 (z=+1.96)")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(lx)
    ax.set_xticklabels([f"{r['section']}({r['quire']})\nn={r['n_folios']}" for r in lrows], fontsize=8)
    ax.set_ylabel("Permutation z-score (2,000 perms)")
    ax.set_title("C. Labels vs Host Folio Paragraphs (ZL3b)")
    ax.legend(fontsize=7.5, loc="upper right")
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_codicology_bifolio_and_labels.png"), dpi=130)
    plt.close(fig)

    # FIG 2: Causal LOQO Folio Adaptation Inversion (Sub|Word vs Word|Sub across Voynich vs 5 Natural Languages)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=130)
    ad = results["exp1c_causal_loqo"]
    ax = axes[0]
    offsets_f2 = {
        "Voynich ZL3b (All)": (-46, -12),
        "Voynich IT2a (All)": (8, -16),
        "ZL3b Herbal_A": (7, 2),
        "ZL3b Balneo_B": (8, -3),
        "ZL3b Stars_B": (7, 4),
        "Latin_CaesarApicius": (-24, 8),
        "Hebrew_WLC_Abjad": (6, 6),
        "Italian_Dante_14c": (7, 2),
        "English_Culpeper_Herbal": (7, 2),
        "Vietnamese_VTB_Syll": (7, 2),
    }
    for r in ad:
        is_v = r["corpus"].startswith("Voynich") or r["corpus"].startswith("ZL3b")
        c = "#d62728" if is_v else "#1f77b4"
        m = "o" if is_v else "s"
        ax.scatter(r["word_given_sub"], r["sub_given_word"], color=c, marker=m, s=70, zorder=4)
        short = r["corpus"].replace("Voynich ", "").replace("_CaesarApicius", "").replace("_Dante_14c", "").replace("_Culpeper_Herbal", " Herb")
        dx, dy = offsets_f2.get(r["corpus"], (5, 3))
        ax.annotate(short, (r["word_given_sub"], r["sub_given_word"]), xytext=(dx, dy), textcoords="offset points", fontsize=7.6)
    ax.set_xlim(-0.06, 1.66)
    ax.set_ylim(-0.33, 0.26)
    ax.axhline(0, color="black", ls="--", lw=0.9)
    ax.axvline(0, color="black", ls="--", lw=0.9)
    ax.set_xlabel("Conditional Whole-Word Cache Gain  Word | Sub  [BPT]")
    ax.set_ylabel("Conditional Subword Drift Gain  Sub | Word  [BPT]")
    ax.set_title("A. Strict LOQO Folio Adaptation Phase Space")
    ax.grid(alpha=0.3)

    ax = axes[1]
    names = [r["corpus"].replace("Voynich ", "V:").replace("_CaesarApicius", "").replace("_Dante_14c", "").replace("_Culpeper_Herbal", " Herb") for r in ad]
    y = np.arange(len(ad))
    ax.barh(y - 0.18, [r["sub_given_word"] for r in ad], 0.35, label="Subword | WordCache", color="#d62728")
    ax.barh(y + 0.18, [r["word_given_sub"] for r in ad], 0.35, label="WordCache | Subword", color="#1f77b4")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Conditional LOQO Lossless Gain [BPT]")
    ax.set_title("B. Subword Drift vs Whole-Word Cache (Kraft=1)")
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_causal_loqo_subword_inversion.png"), dpi=130)
    plt.close(fig)

    # FIG 3: Deconfounded 119-Folio Plant Image-Text Alignment & Parchment Confounding Trap + 1200px Pixel Audit
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), dpi=130)
    mrows = results["exp2_crossmodal"]["mantel_rows"]
    # Panel A: Tier 1 (Global Perm) vs Tier 2 (Within-Quire Perm) z-scores on AllTFIDF & RareTopic
    ax = axes[0]
    t1 = {r["visual_set"]: r for r in mrows if r["tier"] == "Tier1_HerbalA_GlobalPerm"}
    t2 = {r["visual_set"]: r for r in mrows if r["tier"] == "Tier2_HerbalA_WithinQuire"}
    vsets = ["V_color", "V_shape", "V_layout", "V_bg"]
    vlbls = ["Plant\nColor", "Plant\nShape", "Page\nLayout", "Parchment\nBG (Null)"]
    vx = np.arange(len(vsets))
    ax.bar(vx - 0.25, [t1[v]["T_AllTFIDF_z"] for v in vsets], 0.24, label="Global Perm (AllTFIDF)", color="#ff7f0e")
    ax.bar(vx,        [t2[v]["T_AllTFIDF_z"] for v in vsets], 0.24, label="Within-Quire (AllTFIDF)", color="#1f77b4")
    ax.bar(vx + 0.25, [t2[v]["T_RareTopic_z"] for v in vsets], 0.24, label="Within-Quire (RareTopic)", color="#2ca02c")
    ax.axhline(1.96, color="red", ls="--", lw=0.9, label="z=+1.96")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(vx)
    ax.set_xticklabels(vlbls, fontsize=8)
    ax.set_ylabel("Mantel Permutation z-score (Herbal A, n=91)")
    ax.set_title("A. Plant vs Text Alignment & Parchment Trap")
    ax.legend(fontsize=7.2, loc="upper left")
    ax.grid(axis="y", alpha=0.3)

    # Panel B: 1200px Line-Level Right Margin Clearance (Para_Final vs Para_Interior -m/-g vs other)
    ax = axes[1]
    e3 = results["exp3_pixel_1200px"]
    rd = e3["raw_distributions"]
    bp = ax.boxplot(
        [rd["rclear_pi_mg"], rd["rclear_pi_other"], rd["rclear_pf"]],
        tick_labels=[f"Interior -m/-g\n(n={e3['n_mg_yes']})", f"Interior Other\n(n={e3['n_mg_no']})", f"Para_Final\n(n={e3['n_para_final']})"],
        showfliers=False, patch_artist=True,
    )
    for patch, col in zip(bp["boxes"], ["#d62728", "#1f77b4", "#2ca02c"]):
        patch.set_facecolor(col)
        patch.set_alpha(0.65)
    ax.set_ylabel("Right Margin Clearance [Line Pitch Units]")
    ax.set_title(f"B. 1200px Right Margin ({e3['n_exact_matched_folios']} Folios, {e3['n_matched_lines']} Lines)")
    ax.grid(axis="y", alpha=0.3)

    # Panel C: 1200px <-> Obstacle Pre vs Post Pixel Gap Distribution
    ax = axes[2]
    bp2 = ax.boxplot(
        [rd["gap_pre_norm"], rd["gap_post_norm"]],
        tick_labels=[f"Pre-Obstacle\n(med={e3['gap_pre_med_px']:.0f}px)", f"Post-Obstacle\n(med={e3['gap_post_med_px']:.0f}px)"],
        showfliers=False, patch_artist=True,
    )
    for patch, col in zip(bp2["boxes"], ["#ff7f0e", "#9467bd"]):
        patch.set_facecolor(col)
        patch.set_alpha(0.65)
    ax.set_ylabel("Obstacle-to-Ink Gap [Line Pitch Units]")
    ax.set_title(f"C. 1200px <-> Obstacle Gaps (n={e3['n_verified_obs_gaps']} Crossings)")
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig3_crossmodal_parchment_and_1200px.png"), dpi=130)
    plt.close(fig)

    # FIG 4: Minimal Zero-Syntax Hierarchical Generative Pareto Frontier (Exp 4)
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.4), dpi=130)
    p4 = results["exp4_pareto_ladder"]
    # Panel A: Causal LOQO Sub|Word vs Word|Sub trajectory from M1 -> M5 vs Real Voynich
    ax = axes[0]
    cols_m = {"REAL_Voynich_ZL3b": "#000000", "M1_FlatPosMk2": "#7f7f7f", "M2_BifSub_Only": "#1f77b4", "M3_Hier2Tier_SubOnly": "#2ca02c", "M4_Hier2Tier_Cache5": "#d62728", "M5_OverCache22": "#9467bd"}
    off_a = {
        "REAL_Voynich_ZL3b": (8, -3),
        "M1_FlatPosMk2": (7, 2),
        "M2_BifSub_Only": (8, -12),
        "M3_Hier2Tier_SubOnly": (8, 5),
        "M4_Hier2Tier_Cache5": (8, -2),
        "M5_OverCache22": (-72, -13),
    }
    for r in p4:
        mk = "*" if r["model"] == "REAL_Voynich_ZL3b" else "o"
        sz = 180 if r["model"] == "REAL_Voynich_ZL3b" else 80
        ax.scatter(r["loqo_w_given_sub"], r["loqo_sub_given_w"], color=cols_m.get(r["model"], "#333"), marker=mk, s=sz, zorder=5)
        dx, dy = off_a.get(r["model"], (6, 3))
        ax.annotate(r["model"].replace("REAL_Voynich_ZL3b", "REAL Voynich"), (r["loqo_w_given_sub"], r["loqo_sub_given_w"]), xytext=(dx, dy), textcoords="offset points", fontsize=8)
    ax.set_xlim(-0.04, 0.48)
    ax.set_ylim(0.055, 0.245)
    ax.axhline(0, color="gray", ls="--", lw=0.8)
    ax.axvline(0, color="gray", ls="--", lw=0.8)
    ax.set_xlabel("Causal LOQO  Word | Sub  [BPT]")
    ax.set_ylabel("Causal LOQO  Sub | Word  [BPT]")
    ax.set_title("A. Generative Ladder in Causal Adaptation Space")
    ax.grid(alpha=0.3)

    # Panel B: Macro Residual (Stars_B I_excess vs KW>=50%) showing Pareto sweet spot vs overshoot
    ax = axes[1]
    off_b = {
        "REAL_Voynich_ZL3b": (8, 3),
        "M1_FlatPosMk2": (7, 2),
        "M2_BifSub_Only": (7, -10),
        "M3_Hier2Tier_SubOnly": (7, 4),
        "M4_Hier2Tier_Cache5": (7, 2),
        "M5_OverCache22": (-82, -12),
    }
    for r in p4:
        mk = "*" if r["model"] == "REAL_Voynich_ZL3b" else "o"
        sz = 180 if r["model"] == "REAL_Voynich_ZL3b" else 80
        ax.scatter(r["SB_I_ex"], r["SB_KW50"] * 100.0, color=cols_m.get(r["model"], "#333"), marker=mk, s=sz, zorder=5)
        dx, dy = off_b.get(r["model"], (6, 3))
        ax.annotate(r["model"].replace("REAL_Voynich_ZL3b", "REAL Voynich"), (r["SB_I_ex"], r["SB_KW50"] * 100.0), xytext=(dx, dy), textcoords="offset points", fontsize=8)
    ax.set_xlim(-0.01, 0.275)
    ax.set_ylim(6, 48.5)
    ax.set_xlabel("Stars_B Excess MI  I(Word; Folio) [bits]")
    ax.set_ylabel("Stars_B Single-Folio Keywords KW>=50% [%]")
    ax.set_title("B. Macro Specificity Pareto Frontier (Stars B)")
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig4_generative_pareto_frontier.png"), dpi=130)
    plt.close(fig)


def write_csv(path, rows, fieldnames=None):
    if not rows:
        return
    if fieldnames is None:
        fieldnames = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/r6_out")
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--verify-fast", action="store_true")
    ap.add_argument("--replot-from-json", action="store_true")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    json_path = os.path.join(args.out_dir, "results_r6_summary.json")

    if args.replot_from_json:
        res = json.load(open(json_path, encoding="utf-8"))
        make_figures(res, args.out_dir)
        print("Replotted all 4 figures from JSON.")
        return

    manifest = fetch_all_sources(args.data_dir)
    if args.fetch:
        print(json.dumps(manifest, indent=2))
        return

    zl_recs, zl_meta, zl_order = parse_ivtff(os.path.join(args.data_dir, "ZL3b-n.txt"))
    it_recs, it_meta, it_order = parse_ivtff(os.path.join(args.data_dir, "IT2a-n.txt"))
    zl_fw = build_folio_words(zl_recs, True)
    it_fw = build_folio_words(it_recs, True)

    if args.verify_fast:
        # Fast deterministic assertions (~8s): Kraft=1, Conjoint>Facing, Pharma label Char2 vs Exact
        all_c = sorted(set(ch for f in zl_fw for w in zl_fw[f] for ch in w))
        m_base = WBCharNGram(3, all_c); m_base.fit([w for f in zl_order[:100] for w in zl_fw[f]])
        m_loc = WBCharNGram(2, all_c); m_loc.fit(zl_fw["f1r"])
        kerr = verify_kraft_causal_mixture(m_base, m_loc, all_c)
        print(f"[PASS] Kraft=1 causal mixture max_err = {kerr:.3e}")
        e1b = run_exp1b_labels(zl_recs, zl_meta, it_recs, it_meta)
        ph_all = [r for r in e1b["label_alignment_rows"] if r["transcription"] == "ZL3b" and r["section"] == "P" and r["quire"] == "ALL"][0]
        assert ph_all["char2_z"] > 3.0 and abs(ph_all["exact_z"]) < 1.5
        print(f"[PASS] Pharma label dissociation: Char2 z={ph_all['char2_z']:+.2f} vs Exact z={ph_all['exact_z']:+.2f}")
        return

    # Load 5 Natural Language corpora packed into exact ZL3b folio lengths
    nl_raw = {
        "Latin_CaesarApicius": load_gutenberg_tokens([os.path.join(args.data_dir, "latin_caesar_pg218.txt"), os.path.join(args.data_dir, "latin_apicius_pg16439.txt")]),
        "Italian_Dante_14c": load_gutenberg_tokens([os.path.join(args.data_dir, "italian_dante_pg1012.txt")]),
        "English_Culpeper_Herbal": load_gutenberg_tokens([os.path.join(args.data_dir, "english_culpeper_herbal_pg49513.txt")]),
        "Hebrew_WLC_Abjad": load_hebrew_wlc(args.data_dir),
        "Vietnamese_VTB_Syll": load_vietnamese_vtb(args.data_dir),
    }
    nl_fw = {k: pack_nl_to_folio_geom(v, zl_order, zl_fw) for k, v in nl_raw.items()}

    print("[1/5] Running Exp 1A (Codicology & Hierarchical MI)...")
    exp1a = run_exp1a_codicology(zl_fw, zl_meta, zl_order, it_fw, it_meta, it_order, nl_fw)

    print("[2/5] Running Exp 1B (Label <-> Paragraph Alignment)...")
    exp1b = run_exp1b_labels(zl_recs, zl_meta, it_recs, it_meta)

    print("[3/5] Running Exp 1C (Strict LOQO Causal Folio Adaptation)...")
    exp1c = [
        run_causal_loqo_adaptation("Voynich ZL3b (All)", zl_fw, zl_meta, zl_order),
        run_causal_loqo_adaptation("Voynich IT2a (All)", it_fw, it_meta, it_order),
    ]
    for bname, filt in [
        ("ZL3b Herbal_A", lambda m: m.get("I") == "H" and m.get("L") == "A" and m.get("H") == "1"),
        ("ZL3b Balneo_B", lambda m: m.get("I") == "B" and m.get("L") == "B" and m.get("H") == "2"),
        ("ZL3b Stars_B", lambda m: m.get("I") == "S" and m.get("L") == "B" and m.get("H") == "3"),
    ]:
        ef = [f for f in zl_order if filt(zl_meta[f]) and len(zl_fw[f]) >= 20]
        exp1c.append(run_causal_loqo_adaptation(bname, zl_fw, zl_meta, zl_order, eval_fids=ef))
    for nl_name, fw_nl in nl_fw.items():
        exp1c.append(run_causal_loqo_adaptation(nl_name, fw_nl, zl_meta, zl_order))

    print("[4/5] Running Exp 2 (119-Folio Cross-Modal Alignment) & Exp 3 (1200px Pixel Audit)...")
    exp2 = run_exp2_crossmodal(args.data_dir, zl_fw, zl_meta)
    exp3 = run_exp3_pixel_lines(args.data_dir, zl_recs, zl_meta)

    print("[5/5] Running Exp 4 (Minimal Hierarchical Zero-Syntax Generative Ladder)...")
    para_recs = [r for r in zl_recs if r["is_para"]]
    exp4 = [evaluate_pareto_model("REAL_Voynich_ZL3b", para_recs, zl_meta, zl_order)]
    for mode in ["M1_FlatPosMk2", "M2_BifSub_Only", "M3_Hier2Tier_SubOnly", "M4_Hier2Tier_Cache5", "M5_OverCache22"]:
        g = generate_synthetic_corpus(para_recs, mode, seed=42)
        exp4.append(evaluate_pareto_model(mode, g, zl_meta, zl_order))

    # Strip large raw distribution arrays from JSON summary only after plotting? Keep compact rounded lists for replot!
    results = {
        "data_manifest": manifest,
        "exp1a_codicology": exp1a,
        "exp1b_labels": exp1b,
        "exp1c_causal_loqo": exp1c,
        "exp2_crossmodal": exp2,
        "exp3_pixel_1200px": exp3,
        "exp4_pareto_ladder": exp4,
    }
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    # Save machine-readable CSV tables
    cod_flat = []
    for r in exp1a["codicology_rows"]:
        cod_flat.append({
            "label": r["label"], "n_folios": r["n_folios"],
            "RV_char2": round(r["RV"]["char2"], 5), "Conjoint_char2": round(r["Conjoint"]["char2"], 5),
            "Facing_char2": round(r["Facing"]["char2"], 5), "Ref_char2": round(r["SameQ_Other"]["char2"], 5),
            "p_char2_conj_vs_ref": f"{r['p_char2_conj_vs_ref']:.3e}",
            "p_char2_face_vs_ref": f"{r['p_char2_face_vs_ref']:.3e}",
            "p_char2_conj_vs_face": f"{r['p_char2_conj_vs_face']:.3e}",
            "RV_tfidf": round(r["RV"]["tfidf"], 5), "Conjoint_tfidf": round(r["Conjoint"]["tfidf"], 5),
            "Facing_tfidf": round(r["Facing"]["tfidf"], 5), "Ref_tfidf": round(r["SameQ_Other"]["tfidf"], 5),
            "p_tfidf_conj_vs_ref": f"{r['p_tfidf_conj_vs_ref']:.3e}",
            "p_tfidf_face_vs_ref": f"{r['p_tfidf_face_vs_ref']:.3e}",
        })
    write_csv(os.path.join(args.out_dir, "exp1a_codicology_bifolio.csv"), cod_flat)
    write_csv(os.path.join(args.out_dir, "exp1b_label_alignment.csv"), exp1b["label_alignment_rows"])
    write_csv(os.path.join(args.out_dir, "exp1c_causal_loqo_adaptation.csv"), exp1c)
    write_csv(os.path.join(args.out_dir, "exp2_crossmodal_mantel.csv"), exp2["mantel_rows"])
    write_csv(os.path.join(args.out_dir, "exp4_generative_pareto.csv"), exp4)

    make_figures(results, args.out_dir)
    print("DONE! All tables, JSON, and 4 figures written to", args.out_dir)


if __name__ == "__main__":
    main()
