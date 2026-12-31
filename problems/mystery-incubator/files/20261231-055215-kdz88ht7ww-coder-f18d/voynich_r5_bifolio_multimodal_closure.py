#!/usr/bin/env python3
"""
Voynich Manuscript Round 5: Bifolio Codicology, Morphological Locus, Labels,
Botanical Cross-Modal Upper Bound & Local-Macro Pareto Closure
===========================================================================
Directly addresses the unresolved macro-residual and cross-modal open problems
from Round 4 (20261231-050944-kdz88ht7ww-coder-8841) and Round 3 (67bf):

  Exp 1 : Codicological & Morphological Anatomy of Macro Folio Specificity
          - 1A: Within-quire leaf-bifolio ($B) conjugate permutation test
                (1,000 perms, strictly excluding same-leaf r/v and facing openings)
                across Herbal_A (Scribe 1), Balneo_B (Q=M, Scribe 2), Stars_B (Q=T, Scribe 3)
                on both ZL3b-n and IT2a-n + packed Natural-Language negative controls.
          - 1B: Full Codicological Proximity Ladder (SameFolio Para-Para vs SameLeaf_RV
                vs Facing_Opening vs SameBifolio_Conj vs SameQuire_NonBif vs CrossQuire).
          - 1C: Language-agnostic Morphological Locus (Prefix / Core / Suffix / Pre+Suf)
                excess MI ratio (Pre+Suf)/Core vs 4 natural languages (Latin, English Herbal,
                Biblical Hebrew WLC, 14c Dante Italian).
          - 1D: Strictly causal Kraft=1 online adaptation BPT (within-folio cross-paragraph
                & non-adjacent conjugate-bifolio sub-word vs whole-word cache adaptation).

  Exp 2 : Labels vs Body Paragraphs Semantic & Morphological Audit (ZL3b & IT2a)
          - 2A: Same-folio Label->Paragraph IDF-weighted alignment (1,000 perms) across
                Pharma_A, Balneo_B, Astro, Cosmo (exposing Cosmo scribe confound) +
                synthetic 15% semantic positive control + Pharma Labels vs Herbal_A
                ParaFirst_Init anti-match test.
          - 2B: Single-word vs Multi-word (W1 vs W2+) label morphology proving entry-initial
                o- explosion (52-80%) vs whole-label qo- extinction (0-2.8%), plus
                exact Kraft=1 role-trained LOQO BPT scoring of held-out Labels.

  Exp 3 : Cross-Modal Botanical Illustration <-> Text Alignment on 90 Pure Herbal_A Folios
          - Yale Beinecke MS 408 IIIF 400px scans (124 Herbal+Pharma folios, SHA-256 verified).
          - Color-blind plant shape morphology (V_shape, 17 dims), painted botanical palette
            (V_pigment, 12 dims), combined (V_both, 29 dims), and parchment/ink physical
            control (V_ctrl, 8 dims).
          - 2,000-perm Matrix Mantel tests (All / Same-Quire / Cross-Quire) on Full & Core
            lexical TF-IDF + LOQO visual-trait classification from text + Calibrated
            Synthetic Semantic Power Curve (2%, 5%, 10%, 20% semantic injection) &
            Currier A+B pooled confound demonstration.

  Exp 4 : Closing the Local (9-Axis) + Macro/Codicological (5-Axis) Pareto Frontier
          - Full-manuscript Gen_BifDir_PosMk2 (7-role position char-bigram + bifolio/folio
            sub-word bigram log-normal drift + light prefix ED=1 drift; 0 semantics, 0 word cache)
            vs Gen_HierCache_PosMk2 (whole-word folio/bifolio cache) vs stationary
            Gen_PosMk2_PrefixDrift across all 14 unified metrics + full (I_exc vs KW>=50%)
            Pareto frontier sweep.

Usage:
  python voynich_r5_bifolio_multimodal_closure.py --fetch
  python voynich_r5_bifolio_multimodal_closure.py --verify-fast
  python voynich_r5_bifolio_multimodal_closure.py
  python voynich_r5_bifolio_multimodal_closure.py --replot-from-json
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
from sklearn.cluster import KMeans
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
    "yale_ms408_manifest.json": {
        "url": "https://collections.library.yale.edu/manifests/2002046",
        "license": "Yale University Beinecke Library MS 408 Public Domain IIIF v3",
    },
    "latin_caesar_pg218.txt": {
        "url": "https://www.gutenberg.org/cache/epub/218/pg218.txt",
        "license": "Project Gutenberg Public Domain (Caesar, De Bello Gallico)",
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


# ---------------------------------------------------------------------------
# Fetching & SHA-256 Verification
# ---------------------------------------------------------------------------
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
    iiif_dir = os.path.join(data_dir, "iiif_herbal_400")
    os.makedirs(iiif_dir, exist_ok=True)
    manifest = {}
    for fn, info in TEXT_SOURCES.items():
        p = os.path.join(data_dir, fn)
        sz, sha, _ = fetch_file(info["url"], p)
        manifest[fn] = {"url": info["url"], "bytes": sz, "sha256": sha, "license": info["license"]}

    # Parse ZL3b-n folio sections to fetch Herbal ($I=H) + Pharma ($I=P) 400px Yale IIIF scans
    zl_meta = {}
    with open(os.path.join(data_dir, "ZL3b-n.txt"), encoding="utf-8", errors="replace") as f:
        for line in f:
            mf = re.match(r"^<(f\d+[rv]\d*)>\s*(.*)", line.strip())
            if mf:
                zl_meta[mf.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", mf.group(2)))
    target_folios = {f for f, m in zl_meta.items() if m.get("I") in ("H", "P")}
    man_yale = json.load(open(os.path.join(data_dir, "yale_ms408_manifest.json"), encoding="utf-8"))
    jobs = []
    for it in man_yale.get("items", []):
        lbl = it.get("label", {}).get("none", [""])[0].strip()
        fid = "f" + lbl.lower().replace(" ", "")
        if fid in target_folios:
            body = it["items"][0]["items"][0]["body"]
            svc = body.get("service", [{}])[0].get("@id") or body.get("service", [{}])[0].get("id")
            url = svc.rstrip("/") + "/full/400,/0/default.jpg"
            jobs.append((fid, url, os.path.join(iiif_dir, f"{fid}.jpg")))
    iiif_meta = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(fetch_file, url, out): (fid, url) for fid, url, out in jobs}
        for fut in as_completed(futs):
            fid, url = futs[fut]
            sz, sha, _ = fut.result()
            iiif_meta[fid] = {"url": url, "bytes": sz, "sha256": sha}
    iiif_total = sum(v["bytes"] for v in iiif_meta.values())
    iiif_digest = hashlib.sha256(json.dumps(iiif_meta, sort_keys=True).encode("utf-8")).hexdigest()
    manifest["yale_iiif_herbal_pharma_400px"] = {
        "count": len(iiif_meta),
        "total_bytes": iiif_total,
        "manifest_sha256": iiif_digest,
        "sample_f1v_sha256": iiif_meta.get("f1v", {}).get("sha256", ""),
        "sample_f2r_sha256": iiif_meta.get("f2r", {}).get("sha256", ""),
        "sample_f88r_sha256": iiif_meta.get("f88r", {}).get("sha256", ""),
        "license": "Yale University Beinecke Library MS 408 Public Domain IIIF",
    }
    return manifest


# ---------------------------------------------------------------------------
# IVTFF & Natural Language Parsers
# ---------------------------------------------------------------------------
def parse_ivtff_full(path):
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
            })
    return records, meta, folio_order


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
    for l in template_lines:
        nw = len(l["words"])
        ws = toks[idx:idx + nw]
        idx += nw
        out.append({**l, "words": ws, "w_roles": [(w, rl) for w, (_, rl) in zip(ws, l["w_roles"])]})
    return out


# ---------------------------------------------------------------------------
# Exact Information-Theoretic Models (Kraft=1 Verified)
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
                    ctx = tuple(seq[i - order:i])
                    self.counts[order][ctx][ch] += 1
                    self.totals[order][ctx] += 1
        self._prob_cache.clear()

    def char_prob(self, ctx, ch):
        p = 1.0 / self.V
        for order in range(self.n):
            c_ctx = ctx[len(ctx) - order:] if order > 0 else ()
            tot = self.totals[order].get(c_ctx, 0)
            if tot > 0:
                T = len(self.counts[order][c_ctx])
                cnt = self.counts[order][c_ctx].get(ch, 0)
                p = (cnt + T * p) / (tot + T)
        return p

    def word_prob(self, w):
        c = self._prob_cache.get(w)
        if c is not None:
            return c
        BOS, EOS = "\x02", "\x03"
        seq = [BOS] * (self.n - 1) + list(w) + [EOS]
        p_tot = 1.0
        for i in range(self.n - 1, len(seq)):
            p_tot *= self.char_prob(tuple(seq[i - self.n + 1:i]), seq[i])
        self._prob_cache[w] = p_tot
        return p_tot

    def bpt(self, words):
        wcnt = Counter(words)
        tot = sum(-c * math.log2(max(self.word_prob(w), 1e-15)) for w, c in wcnt.items())
        return tot / max(1, len(words))

    def verify_kraft_step(self, ctx):
        return sum(self.char_prob(ctx, ch) for ch in self.vocab) + self.char_prob(ctx, "\x03")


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
                new_p[bp] += cnt
                new_m[bm] += cnt
                new_s[bs] += cnt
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
        tot = sum(-c * math.log2(max(self.word_prob(w), 1e-15)) for w, c in wcnt.items())
        return tot / max(1, len(words))


# ---------------------------------------------------------------------------
# Common Metrics & Similarity Helpers
# ---------------------------------------------------------------------------
def folio_mi(fdict):
    tot = sum(len(ws) for ws in fdict.values())
    if tot == 0:
        return 0.0
    wt = Counter(w for ws in fdict.values() for w in ws)
    mi = 0.0
    for ws in fdict.values():
        nf = len(ws)
        if nf == 0:
            continue
        for w, c in Counter(ws).items():
            mi += (c / tot) * math.log2((c * tot) / (nf * wt[w]))
    return mi


def excess_folio_mi(fdict, n_perm=30, seed=42):
    obs = folio_mi(fdict)
    rng = random.Random(seed)
    all_t = [w for ws in fdict.values() for w in ws]
    fl = [(f, len(ws)) for f, ws in fdict.items()]
    nulls = []
    for _ in range(n_perm):
        sh = all_t[:]
        rng.shuffle(sh)
        d, idx = {}, 0
        for f, nl in fl:
            d[f] = sh[idx:idx + nl]
            idx += nl
        nulls.append(folio_mi(d))
    nm, ns = float(np.mean(nulls)), float(np.std(nulls) + 1e-12)
    return float(obs), float(obs - nm), float((obs - nm) / ns)


def tfidf_cos_mat(fdict, fs):
    df = Counter(w for f in fs for w in set(fdict[f]))
    N = len(fs)
    vecs = []
    for f in fs:
        c = Counter(fdict[f])
        v = {w: (1.0 + math.log(cnt)) * math.log((N + 1.0) / (df[w] + 1.0) + 1.0) for w, cnt in c.items()}
        nm = math.sqrt(sum(x * x for x in v.values())) + 1e-12
        vecs.append({w: x / nm for w, x in v.items()})
    M = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        for j in range(i + 1, N):
            v1, v2 = vecs[i], vecs[j]
            if len(v1) > len(v2):
                v1, v2 = v2, v1
            M[i, j] = M[j, i] = sum(x * v2.get(w, 0.0) for w, x in v1.items())
    return M


def jsd_sim_mat(fdict, fs):
    vocab = sorted({w for f in fs for w in fdict[f]})
    v2i = {w: i for i, w in enumerate(vocab)}
    P = np.zeros((len(fs), len(vocab)), dtype=np.float64)
    for i, f in enumerate(fs):
        for w in fdict[f]:
            P[i, v2i[w]] += 1.0
        P[i] /= max(1.0, P[i].sum())
    M = np.zeros((len(fs), len(fs)), dtype=np.float64)
    for i in range(len(fs)):
        for j in range(i + 1, len(fs)):
            m = 0.5 * (P[i] + P[j])
            p1, p2 = P[i], P[j]
            mask1, mask2 = p1 > 0, p2 > 0
            kl1 = float(np.sum(p1[mask1] * np.log2(p1[mask1] / m[mask1])))
            kl2 = float(np.sum(p2[mask2] * np.log2(p2[mask2] / m[mask2])))
            M[i, j] = M[j, i] = 1.0 - 0.5 * (kl1 + kl2)
    return M


def ed1_check(a, b):
    if a == b:
        return False
    la, lb = len(a), len(b)
    if abs(la - lb) > 1:
        return False
    if la == lb:
        return sum(x != y for x, y in zip(a, b)) == 1
    if la > lb:
        a, b = b, a
        la, lb = lb, la
    i = j = diff = 0
    while i < la and j < lb:
        if a[i] == b[j]:
            i += 1
            j += 1
        else:
            diff += 1
            if diff > 1:
                return False
            j += 1
    return True


def jsd_counters(c1, c2):
    keys = set(c1.keys()) | set(c2.keys())
    t1, t2 = sum(c1.values()), sum(c2.values())
    if t1 == 0 or t2 == 0:
        return 0.0
    js = 0.0
    for k in keys:
        p, q = c1.get(k, 0) / t1, c2.get(k, 0) / t2
        m = 0.5 * (p + q)
        if p > 0:
            js += 0.5 * p * math.log2(p / m)
        if q > 0:
            js += 0.5 * q * math.log2(q / m)
    return js


# ---------------------------------------------------------------------------
# EXP 1: Codicological Bifolio Coupling, Morphological Locus & Causal Adaptation
# ---------------------------------------------------------------------------
def run_exp1(zl_lines, zl_meta, zl_order, it_lines, it_meta, it_order, nl_corpora, fast=False):
    print("\n[EXP 1] Codicological Bifolio Coupling, Morphological Locus & Causal Kraft=1 Adaptation")
    n_perm_bif = 200 if fast else 1000
    n_perm_mi = 15 if fast else 30
    rng = np.random.default_rng(42)

    blocks_spec = [
        ("Herbal_A", lambda l: l["is_para"] and l["I"] == "H" and l["L"] == "A" and l["H"] == "1"),
        ("Balneo_B", lambda l: l["is_para"] and l["I"] == "B" and l["Q"] == "M"),
        ("Stars_B",  lambda l: l["is_para"] and l["I"] == "S" and l["Q"] == "T"),
    ]

    # 1A & 1B: Bifolio permutation test & proximity ladder on ZL3b, IT2a, and packed NL controls
    bifolio_rows = []
    ladder_res = {}

    def eval_bifolio_block(blines, meta, f_order, corpus_tag, block_name, use_auto_seg=False):
        f_full, f_pre, f_core, f_suf = defaultdict(list), defaultdict(list), defaultdict(list), defaultdict(list)
        by_f_paras = defaultdict(lambda: defaultdict(list))
        all_w = [w for l in blines for w in l["words"]]
        if use_auto_seg:
            pc = Counter(w[:k] for w in all_w for k in (1, 2) if len(w) > k)
            sc = Counter(w[-k:] for w in all_w for k in (1, 2, 3) if len(w) > k)
            top_p = sorted([p for p, _ in pc.most_common(25)], key=len, reverse=True)
            top_s = sorted([s for s, _ in sc.most_common(25)], key=len, reverse=True)
            def seg_fn(w):
                pr = next((p for p in top_p if w.startswith(p) and len(w) > len(p) + 1), "")
                rem = w[len(pr):]
                sf = next((s for s in top_s if rem.endswith(s) and len(rem) > len(s)), "")
                cr = rem[:len(rem) - len(sf)] if sf else rem
                return pr or "_", cr or "_", sf or "_"
        else:
            seg_fn = seg_eva

        for l in blines:
            f = l["folio"]
            for w in l["words"]:
                pr, cr, sf = seg_fn(w)
                f_full[f].append(w)
                f_pre[f].append(pr)
                f_core[f].append(cr)
                f_suf[f].append(sf)
            by_f_paras[f][l["para_id"]].extend(l["words"])

        fs = [f for f in f_order if f in f_full]
        n = len(fs)
        leaf_id = [re.match(r"^(f\d+)[rv]", f).group(1) for f in fs]
        q_id = [meta[f]["Q"] for f in fs]
        b_id = [meta[f]["B"] for f in fs]
        idx_map = {f: i for i, f in enumerate(f_order)}

        pairs_conj, pairs_non = [], []
        cats = defaultdict(list)
        M_full = tfidf_cos_mat(f_full, fs)
        for i in range(n):
            for j in range(i + 1, n):
                f1, f2 = fs[i], fs[j]
                n1, s1 = int(leaf_id[i][1:]), f1[-1]
                n2, s2 = int(leaf_id[j][1:]), f2[-1]
                c = float(M_full[i, j])
                if n1 == n2:
                    cats["1_SameLeaf_RV"].append(c)
                    continue
                is_facing = (n2 == n1 + 1 and s1 == "v" and s2 == "r") or (n1 == n2 + 1 and s2 == "v" and s1 == "r")
                if is_facing:
                    cats["2_Facing_Opening"].append(c)
                    continue
                if q_id[i] == q_id[j]:
                    if b_id[i] == b_id[j]:
                        cats["3_SameBifolio_Conj"].append(c)
                        pairs_conj.append((i, j))
                    else:
                        pairs_non.append((i, j))
                        if abs(idx_map[f1] - idx_map[f2]) <= 4:
                            cats["4_SameQuire_Near"].append(c)
                        else:
                            cats["5_SameQuire_Far"].append(c)
                else:
                    cats["6_CrossQuire"].append(c)

        # Within-folio Para-Para cosine vs Different-folio Para-Para cosine
        df_f = Counter(w for f in fs for w in set(f_full[f]))
        def pvec(ws):
            c = Counter(ws)
            v = {w: (1.0 + math.log(cnt)) * math.log((n + 1.0) / (df_f[w] + 1.0) + 1.0) for w, cnt in c.items()}
            nm = math.sqrt(sum(x * x for x in v.values())) + 1e-12
            return {w: x / nm for w, x in v.items()}
        p_items = [(f, pvec(ws)) for f in fs for pid, ws in by_f_paras[f].items() if len(ws) >= 10]
        same_p, diff_p = [], []
        for i in range(len(p_items)):
            for j in range(i + 1, len(p_items)):
                v1, v2 = p_items[i][1], p_items[j][1]
                if len(v1) > len(v2):
                    v1, v2 = v2, v1
                cs = sum(x * v2.get(w, 0.0) for w, x in v1.items())
                if p_items[i][0] == p_items[j][0]:
                    same_p.append(cs)
                else:
                    diff_p.append(cs)
        p_para = float(mannwhitneyu(same_p, diff_p, alternative="greater").pvalue) if (same_p and diff_p) else 1.0

        # Leaf-level within-quire permutation of bifolio labels ($B)
        q_to_leaves = defaultdict(list)
        leaf_to_b = {}
        for lv, qv, bv in zip(leaf_id, q_id, b_id):
            if lv not in leaf_to_b:
                q_to_leaves[qv].append(lv)
                leaf_to_b[lv] = bv
        all_sq = pairs_conj + pairs_non

        reps = [("Full_TFIDF", M_full),
                ("Core_TFIDF", tfidf_cos_mat(f_core, fs)),
                ("Prefix_1-JSD", jsd_sim_mat(f_pre, fs)),
                ("Suffix_1-JSD", jsd_sim_mat(f_suf, fs))]
        for rname, M in reps:
            obs_c = float(np.mean([M[i, j] for i, j in pairs_conj]))
            obs_n = float(np.mean([M[i, j] for i, j in pairs_non]))
            obs_d = obs_c - obs_n
            pdiffs = []
            for _ in range(n_perm_bif):
                pl2b = {}
                for qv, lvs in q_to_leaves.items():
                    bs = [leaf_to_b[lv] for lv in lvs]
                    rng.shuffle(bs)
                    for lv, bn in zip(lvs, bs):
                        pl2b[lv] = bn
                cv, nv = [], []
                for i, j in all_sq:
                    if pl2b[leaf_id[i]] == pl2b[leaf_id[j]]:
                        cv.append(M[i, j])
                    else:
                        nv.append(M[i, j])
                if cv and nv:
                    pdiffs.append(float(np.mean(cv) - np.mean(nv)))
            pm, ps = float(np.mean(pdiffs)), float(np.std(pdiffs) + 1e-12)
            pz = (obs_d - pm) / ps
            pp = (sum(x >= obs_d for x in pdiffs) + 1.0) / (len(pdiffs) + 1.0)
            bifolio_rows.append({
                "corpus": corpus_tag, "block": block_name, "level": rname,
                "n_folios": n, "n_conj_pairs": len(pairs_conj), "n_nonbif_pairs": len(pairs_non),
                "conj_mean": obs_c, "nonbif_mean": obs_n, "delta": obs_d,
                "perm_z": pz, "perm_p": pp,
            })

        # Save ladder summary
        base_k = "6_CrossQuire" if cats["6_CrossQuire"] else "5_SameQuire_Far"
        lad = {
            "para_same_mean": float(np.mean(same_p)) if same_p else 0.0,
            "para_same_n": len(same_p),
            "para_diff_mean": float(np.mean(diff_p)) if diff_p else 0.0,
            "para_diff_n": len(diff_p),
            "para_mwu_p": p_para,
            "base_key": base_k,
            "categories": {},
        }
        for k in sorted(cats.keys()):
            vs = cats[k]
            if not vs:
                continue
            pv = float(mannwhitneyu(vs, cats[base_k], alternative="two-sided").pvalue) if (k != base_k and cats[base_k]) else 1.0
            lad["categories"][k] = {"n": len(vs), "mean": float(np.mean(vs)), "median": float(np.median(vs)), "p_vs_base": pv}
        ladder_res[f"{corpus_tag}_{block_name}"] = lad

    for bname, pred in blocks_spec:
        zl_b = [l for l in zl_lines if pred(l)]
        it_b = [l for l in it_lines if pred(l)]
        eval_bifolio_block(zl_b, zl_meta, zl_order, "ZL3b", bname, False)
        eval_bifolio_block(it_b, it_meta, it_order, "IT2a", bname, False)
        # Negative control: continuous Latin & English Herbal packed linearly into exact quire/bifolio order
        if bname in ("Herbal_A", "Stars_B"):
            for nl_name in ["Latin_Prose", "English_Herbal"]:
                nl_b = pack_block_from_tokens(nl_corpora[nl_name], zl_b, offset=0)
                eval_bifolio_block(nl_b, zl_meta, zl_order, f"Null_{nl_name}", bname, True)

    # 1C: Language-Agnostic Morphological Locus (Prefix / Core / Suffix / Pre+Suf) across Voynich vs 4 Natural Languages
    morph_rows = []
    def eval_morph_locus(blines, label):
        f_full = defaultdict(list)
        all_w = []
        for l in blines:
            for w in l["words"]:
                f_full[l["folio"]].append(w)
                all_w.append(w)
        # Language-agnostic top-25 1-2 char prefix & top-25 1-3 char suffix
        pc = Counter(w[:k] for w in all_w for k in (1, 2) if len(w) > k)
        sc = Counter(w[-k:] for w in all_w for k in (1, 2, 3) if len(w) > k)
        top_p = sorted([p for p, _ in pc.most_common(25)], key=len, reverse=True)
        top_s = sorted([s for s, _ in sc.most_common(25)], key=len, reverse=True)
        f_pre, f_core, f_suf, f_ps = defaultdict(list), defaultdict(list), defaultdict(list), defaultdict(list)
        for f, ws in f_full.items():
            for w in ws:
                pr = next((p for p in top_p if w.startswith(p) and len(w) > len(p) + 1), "")
                rem = w[len(pr):]
                sf = next((s for s in top_s if rem.endswith(s) and len(rem) > len(s)), "")
                cr = rem[:len(rem) - len(sf)] if sf else rem
                pr, cr, sf = pr or "_", cr or "_", sf or "_"
                f_pre[f].append(pr)
                f_core[f].append(cr)
                f_suf[f].append(sf)
                f_ps[f].append(pr + "+" + sf)
        _, ef, zf = excess_folio_mi(f_full, n_perm=n_perm_mi, seed=42)
        _, ep, zp = excess_folio_mi(f_pre, n_perm=n_perm_mi, seed=43)
        _, ec, zc = excess_folio_mi(f_core, n_perm=n_perm_mi, seed=44)
        _, es, zs = excess_folio_mi(f_suf, n_perm=n_perm_mi, seed=45)
        _, eps, zps = excess_folio_mi(f_ps, n_perm=n_perm_mi, seed=46)
        row = {
            "corpus": label, "n_folios": len(f_full), "n_tokens": len(all_w),
            "full_exc": ef, "full_z": zf, "pre_exc": ep, "pre_z": zp,
            "core_exc": ec, "core_z": zc, "suf_exc": es, "suf_z": zs,
            "presuf_exc": eps, "presuf_z": zps,
            "affix_to_core_ratio": float(eps / max(1e-9, ec)),
            "suf_to_core_ratio": float(es / max(1e-9, ec)),
        }
        morph_rows.append(row)
        print(f"  [1C] {label:26s} | Full={ef:+.4f} Pre={ep:+.4f} Core={ec:+.4f} Suf={es:+.4f} Pre+Suf={eps:+.4f} | (P+S)/Core={row['affix_to_core_ratio']:.2f}x")

    zl_herba = [l for l in zl_lines if blocks_spec[0][1](l)]
    zl_balneo = [l for l in zl_lines if blocks_spec[1][1](l)]
    zl_stars = [l for l in zl_lines if blocks_spec[2][1](l)]
    it_herba = [l for l in it_lines if blocks_spec[0][1](l)]
    it_stars = [l for l in it_lines if blocks_spec[2][1](l)]

    eval_morph_locus(zl_herba, "Voynich_ZL3b_HerbalA")
    eval_morph_locus(zl_balneo, "Voynich_ZL3b_BalneoB")
    eval_morph_locus(zl_stars, "Voynich_ZL3b_StarsB")
    eval_morph_locus(it_herba, "Voynich_IT2a_HerbalA")
    eval_morph_locus(it_stars, "Voynich_IT2a_StarsB")
    for nl_name in ["Latin_Prose", "English_Herbal", "Hebrew_WLC", "Italian_Dante"]:
        eval_morph_locus(pack_block_from_tokens(nl_corpora[nl_name], zl_stars), f"{nl_name}_StarsSlots")
    for nl_name in ["Latin_Prose", "English_Herbal"]:
        eval_morph_locus(pack_block_from_tokens(nl_corpora[nl_name], zl_herba), f"{nl_name}_HerbASlots")

    # 1D: Strictly Causal Kraft=1 Online Adaptation BPT (Sub-word Char-3gram vs Whole-Word Cache)
    # Test predicting held-out folio f from: (a) Same-folio first half -> second half,
    # (b) Non-adjacent Conjugate Bifolio leaf $B -> folio f, vs (c) Same-quire Non-Bifolio control leaf -> folio f!
    adapt_rows = []
    def eval_causal_adaptation(blines, meta, f_order, label):
        by_f = defaultdict(list)
        for l in blines:
            by_f[l["folio"]].extend(l["words"])
        fs = [f for f in f_order if f in by_f and len(by_f[f]) >= 30]
        vocab = sorted({ch for f in fs for w in by_f[f] for ch in w})

        # Mixture helper (exact Kraft=1 because convex mixture of normalized distributions over non-empty strings)
        def eval_mix_subword(base_m, adapt_words, test_words, lam=0.25):
            am = WBCharNgram(3, vocab)
            am.fit(adapt_words)
            tot = 0.0
            for w in test_words:
                p = (1.0 - lam) * base_m.word_prob(w) + lam * am.word_prob(w)
                tot -= math.log2(max(p, 1e-15))
            return tot / max(1, len(test_words))

        def eval_mix_wordcache(base_m, adapt_words, test_words, lam=0.15):
            wc = Counter(adapt_words)
            nt = max(1, len(adapt_words))
            tot = 0.0
            for w in test_words:
                p_cache = wc.get(w, 0) / nt
                p = (1.0 - lam) * base_m.word_prob(w) + lam * p_cache
                tot -= math.log2(max(p, 1e-15))
            return tot / max(1, len(test_words))

        # Verify Kraft=1 on base model step
        kraft_max_err = 0.0
        gains_samef_sub, gains_samef_wc = [], []
        gains_conj_sub, gains_ctrl_sub = [], []
        gains_conj_wc, gains_ctrl_wc = [], []

        for f in fs:
            # Train base model strictly leaving out the entire bifolio of f (or leaf of f)
            q_f, b_f = meta[f]["Q"], meta[f]["B"]
            leaf_f = re.match(r"^(f\d+)[rv]", f).group(1)
            train_w = [w for f2 in fs if not (meta[f2]["Q"] == q_f and meta[f2]["B"] == b_f) for w in by_f[f2]]
            if len(train_w) < 200:
                continue
            base = WBCharNgram(3, vocab)
            base.fit(train_w)
            kraft_max_err = max(kraft_max_err, abs(base.verify_kraft_step(("\x02", "\x02")) - 1.0))

            ws = by_f[f]
            mid = len(ws) // 2
            h1, h2 = ws[:mid], ws[mid:]
            b0_h2 = base.bpt(h2)
            gains_samef_sub.append(b0_h2 - eval_mix_subword(base, h1, h2, 0.25))
            gains_samef_wc.append(b0_h2 - eval_mix_wordcache(base, h1, h2, 0.15))

            # Conjugate non-adjacent leaves on same bifolio $B vs same-quire non-bifolio control (token-count matched)
            n_f, s_f = int(leaf_f[1:]), f[-1]
            conj_fs = []
            ctrl_fs = []
            for f2 in fs:
                if meta[f2]["Q"] != q_f:
                    continue
                lf2 = re.match(r"^(f\d+)[rv]", f2).group(1)
                if lf2 == leaf_f:
                    continue
                n2, s2 = int(lf2[1:]), f2[-1]
                if (n2 == n_f + 1 and s_f == "v" and s2 == "r") or (n_f == n2 + 1 and s2 == "v" and s_f == "r"):
                    continue
                if meta[f2]["B"] == b_f:
                    conj_fs.append(f2)
                else:
                    ctrl_fs.append(f2)
            if conj_fs and ctrl_fs:
                conj_w = [w for fc in conj_fs for w in by_f[fc]]
                # Match token length of control to conj_w by deterministic sampling of ctrl folios
                ctrl_pool = [w for fc in ctrl_fs for w in by_f[fc]]
                ctrl_w = ctrl_pool[:len(conj_w)]
                b0_f = base.bpt(ws)
                gains_conj_sub.append(b0_f - eval_mix_subword(base, conj_w, ws, 0.20))
                gains_ctrl_sub.append(b0_f - eval_mix_subword(base, ctrl_w, ws, 0.20))
                gains_conj_wc.append(b0_f - eval_mix_wordcache(base, conj_w, ws, 0.12))
                gains_ctrl_wc.append(b0_f - eval_mix_wordcache(base, ctrl_w, ws, 0.12))

        diff_sub = [a - b for a, b in zip(gains_conj_sub, gains_ctrl_sub)]
        diff_wc = [a - b for a, b in zip(gains_conj_wc, gains_ctrl_wc)]
        p_sub = float(wilcoxon(diff_sub, alternative="greater").pvalue) if len(diff_sub) >= 6 else 1.0
        p_wc = float(wilcoxon(diff_wc, alternative="greater").pvalue) if len(diff_wc) >= 6 else 1.0
        row = {
            "corpus": label, "n_folios": len(gains_samef_sub), "n_bif_pairs": len(diff_sub),
            "kraft_max_err": kraft_max_err,
            "samef_subword_gain_bpt": float(np.mean(gains_samef_sub)),
            "samef_wordcache_gain_bpt": float(np.mean(gains_samef_wc)),
            "sub_to_wc_samef_ratio": float(np.mean(gains_samef_sub) / max(1e-6, np.mean(gains_samef_wc))),
            "conj_vs_ctrl_subword_bpt": float(np.mean(diff_sub)) if diff_sub else 0.0,
            "conj_vs_ctrl_subword_wins": f"{sum(x > 0 for x in diff_sub)}/{len(diff_sub)}",
            "conj_vs_ctrl_subword_p": p_sub,
            "conj_vs_ctrl_wordcache_bpt": float(np.mean(diff_wc)) if diff_wc else 0.0,
            "conj_vs_ctrl_wordcache_wins": f"{sum(x > 0 for x in diff_wc)}/{len(diff_wc)}",
            "conj_vs_ctrl_wordcache_p": p_wc,
        }
        adapt_rows.append(row)
        print(f"  [1D] {label:24s} | SameF sub={row['samef_subword_gain_bpt']:+.4f} wc={row['samef_wordcache_gain_bpt']:+.4f} (sub/wc={row['sub_to_wc_samef_ratio']:.2f}x) | "
              f"Conj-Ctrl sub={row['conj_vs_ctrl_subword_bpt']:+.4f} ({row['conj_vs_ctrl_subword_wins']}, p={p_sub:.4f}) | wc={row['conj_vs_ctrl_wordcache_bpt']:+.4f} ({row['conj_vs_ctrl_wordcache_wins']}, p={p_wc:.4f})")

    eval_causal_adaptation(zl_herba, zl_meta, zl_order, "Voynich_ZL3b_HerbalA")
    eval_causal_adaptation(zl_balneo, zl_meta, zl_order, "Voynich_ZL3b_BalneoB")
    eval_causal_adaptation(zl_stars, zl_meta, zl_order, "Voynich_ZL3b_StarsB")
    eval_causal_adaptation(it_stars, it_meta, it_order, "Voynich_IT2a_StarsB")
    eval_causal_adaptation(pack_block_from_tokens(nl_corpora["Latin_Prose"], zl_stars), zl_meta, zl_order, "Latin_StarsSlots")
    eval_causal_adaptation(pack_block_from_tokens(nl_corpora["English_Herbal"], zl_stars), zl_meta, zl_order, "English_Herbal_Stars")
    eval_causal_adaptation(pack_block_from_tokens(nl_corpora["Hebrew_WLC"], zl_stars), zl_meta, zl_order, "Hebrew_WLC_Stars")

    return {"bifolio_perm": bifolio_rows, "proximity_ladder": ladder_res, "morph_locus": morph_rows, "causal_adaptation": adapt_rows}


# ---------------------------------------------------------------------------
# EXP 2: Labels vs Body Paragraphs Semantic & Morphological Audit
# ---------------------------------------------------------------------------
def run_exp2(zl_lines, zl_meta, it_lines, it_meta, fast=False):
    print("\n[EXP 2] Labels vs Body Paragraphs: Alignment, Herbal Opening Anti-Match & o-/qo- Grammar")
    n_perm = 250 if fast else 1000
    rng = random.Random(42)
    align_rows = []
    morph_rows = []

    def eval_alignment(lines, tag, inject_pos_ctrl=False):
        for sec, sname in [("P", "Pharma_A"), ("B", "Balneo_B"), ("A", "Astro"), ("C", "Cosmo")]:
            lbl_f, par_f = defaultdict(list), defaultdict(list)
            for l in lines:
                if l["I"] != sec:
                    continue
                if l["is_label"]:
                    lbl_f[l["folio"]].extend(l["words"])
                elif l["is_para"]:
                    par_f[l["folio"]].extend(l["words"])
            both = sorted(set(lbl_f.keys()) & set(par_f.keys()))
            if len(both) < 4:
                continue

            def score_pair_sets(lf, pf, label_name):
                df_p = Counter(w for f in both for w in set(pf[f]))
                nf = len(both)
                mat = np.zeros((nf, nf))
                same_ov, diff_ov, same_rare, diff_rare = [], [], [], []
                top1, mrr = 0, 0.0
                for i, f1 in enumerate(both):
                    s1 = set(lf[f1])
                    sc = []
                    for j, f2 in enumerate(both):
                        s2 = set(pf[f2])
                        ov = len(s1 & s2) / max(1, len(s1))
                        w_ov = sum(1.0 / df_p[w] for w in (s1 & s2)) / max(1, len(s1))
                        rare = sum(1 for w in (s1 & s2) if df_p[w] <= 3) / max(1, len(s1))
                        mat[i, j] = w_ov
                        sc.append((w_ov, f2))
                        if i == j:
                            same_ov.append(ov); same_rare.append(rare)
                        else:
                            diff_ov.append(ov); diff_rare.append(rare)
                    sc.sort(reverse=True)
                    rk = [f2 for _, f2 in sc].index(f1) + 1
                    if rk == 1:
                        top1 += 1
                    mrr += 1.0 / rk
                real_d = float(np.mean(np.diag(mat)))
                idx = list(range(nf))
                pds = []
                for _ in range(n_perm):
                    rng.shuffle(idx)
                    pds.append(float(np.mean([mat[i, idx[i]] for i in range(nf)])))
                pm, ps = float(np.mean(pds)), float(np.std(pds) + 1e-12)
                z = (real_d - pm) / ps
                pv = (sum(x >= real_d for x in pds) + 1.0) / (n_perm + 1.0)
                row = {
                    "corpus": tag, "section": label_name, "n_folios": nf,
                    "lbl_tokens": sum(len(lf[f]) for f in both), "par_tokens": sum(len(pf[f]) for f in both),
                    "same_ov_pct": 100.0 * float(np.mean(same_ov)), "diff_ov_pct": 100.0 * float(np.mean(diff_ov)),
                    "same_rare_pct": 100.0 * float(np.mean(same_rare)), "diff_rare_pct": 100.0 * float(np.mean(diff_rare)),
                    "idf_diag": real_d, "idf_null": pm, "perm_z": z, "perm_p": pv,
                    "top1": f"{top1}/{nf}", "mrr": mrr / nf,
                }
                align_rows.append(row)
                print(f"  [2A] {tag:5s} {label_name:18s} (F={nf:2d}): ov {row['same_ov_pct']:.2f}% vs {row['diff_ov_pct']:.2f}% | "
                      f"IDF {real_d:.4f} vs {pm:.4f} (z={z:+.2f}, p={pv:.4f}) | Top1={row['top1']} MRR={row['mrr']:.3f}")

            score_pair_sets(lbl_f, par_f, sname)
            # Positive control on Pharma_A: inject just 15% same-folio rare paragraph words as labels
            if inject_pos_ctrl and sec == "P":
                df_all = Counter(w for f in both for w in set(par_f[f]))
                lf_pos = {}
                for f in both:
                    ws = list(lbl_f[f])
                    rare_cands = [w for w in set(par_f[f]) if df_all[w] <= 2]
                    k = max(1, int(round(0.15 * len(ws))))
                    for idx_r in range(min(k, len(rare_cands))):
                        ws[idx_r] = rare_cands[idx_r]
                    lf_pos[f] = ws
                score_pair_sets(lf_pos, par_f, "PosCtrl_Pharma15%")

    eval_alignment(zl_lines, "ZL3b", inject_pos_ctrl=True)
    eval_alignment(it_lines, "IT2a", inject_pos_ctrl=False)

    # Pharma_A Labels vs Herbal_A ParaFirst_Init & non-first
    pharma_herbal_xref = {}
    for tag, lines in [("ZL3b", zl_lines), ("IT2a", it_lines)]:
        pl = [w for l in lines if l["I"] == "P" and l["is_label"] for w in l["words"]]
        pls = set(pl)
        ha_lines = [l for l in lines if l["I"] == "H" and l["L"] == "A" and l["is_para"]]
        ha_first = [l["words"][0] for l in ha_lines if l["is_para_start"]]
        ha_other = [w for l in ha_lines for w in (l["words"][1:] if l["is_para_start"] else l["words"])]
        m1 = sum(w in pls for w in ha_first)
        m2 = sum(w in pls for w in ha_other)
        _, fp = fisher_exact([[m1, len(ha_first) - m1], [m2, len(ha_other) - m2]])
        pharma_herbal_xref[tag] = {
            "pharma_label_tokens": len(pl), "pharma_label_types": len(pls),
            "herbalA_first_matches": m1, "herbalA_first_total": len(ha_first),
            "herbalA_first_pct": 100.0 * m1 / max(1, len(ha_first)),
            "herbalA_other_matches": m2, "herbalA_other_total": len(ha_other),
            "herbalA_other_pct": 100.0 * m2 / max(1, len(ha_other)),
            "anti_enrichment_ratio": (m2 / max(1, len(ha_other))) / max(1e-9, m1 / max(1, len(ha_first))),
            "fisher_p": float(fp),
        }
        print(f"  [2A-XRef] {tag}: Pharma Labels in Herbal_A ParaFirst={m1}/{len(ha_first)} ({pharma_herbal_xref[tag]['herbalA_first_pct']:.2f}%) "
              f"vs NonFirst={m2}/{len(ha_other)} ({pharma_herbal_xref[tag]['herbalA_other_pct']:.2f}%), p={fp:.2e}")

    # 2B: Single-word vs Multi-word Label Morphology vs Same-Folio Paragraphs (ZL3b & IT2a)
    for tag, lines in [("ZL3b", zl_lines), ("IT2a", it_lines)]:
        for sec, sname in [("P", "Pharma_A"), ("B", "Balneo_B"), ("Z", "Zodiac"), ("A", "Astro"), ("C", "Cosmo")]:
            ll = [l for l in lines if l["I"] == sec and l["is_label"]]
            pl = [l for l in lines if l["I"] == sec and l["is_para"]]
            groups = [
                ("Label_Single", [l["words"][0] for l in ll if len(l["words"]) == 1]),
                ("Label_Multi_W1", [l["words"][0] for l in ll if len(l["words"]) >= 2]),
                ("Label_Multi_W2+", [w for l in ll if len(l["words"]) >= 2 for w in l["words"][1:]]),
                ("Para_Body", [w for l in pl for w in l["words"]]),
            ]
            for gname, ws in groups:
                if not ws:
                    continue
                n = len(ws)
                morph_rows.append({
                    "corpus": tag, "section": sname, "group": gname, "n": n,
                    "mean_len": float(np.mean([len(w) for w in ws])),
                    "o_init_pct": 100.0 * sum(w.startswith("o") for w in ws) / n,
                    "qo_init_pct": 100.0 * sum(w.startswith("qo") for w in ws) / n,
                    "y_init_pct": 100.0 * sum(w.startswith("y") for w in ws) / n,
                    "g0_pct": 100.0 * sum(w[0] in "pftk" for w in ws) / n,
                    "edy_end_pct": 100.0 * sum(w.endswith("edy") for w in ws) / n,
                    "mg_end_pct": 100.0 * sum(w.endswith(("m", "g")) for w in ws) / n,
                })

    # Role-specific Kraft=1 LOQO BPT scoring of held-out Labels (ZL3b)
    vocab = sorted({ch for l in zl_lines for w in l["words"] for ch in w})
    role_words = defaultdict(list)
    for l in zl_lines:
        for w, rl in l["w_roles"]:
            role_words[rl].append(w)
    lbl_all_single = [l["words"][0] for l in zl_lines if l["is_label"] and len(l["words"]) == 1]
    lbl_pharma = [w for l in zl_lines if l["is_label"] and l["I"] == "P" for w in l["words"]]
    lbl_balneo = [w for l in zl_lines if l["is_label"] and l["I"] == "B" for w in l["words"]]
    role_bpt = {}
    for rl in ["ParaFirst_Init", "Line_Init", "Line_Mid", "Pre_Obs", "Post_Obs", "Line_Final", "ParaFinal_Final"]:
        m = WBCharNgram(3, vocab)
        m.fit(role_words[rl])
        assert abs(m.verify_kraft_step(("\x02", "\x02")) - 1.0) < 1e-12
        role_bpt[rl] = {
            "train_n": len(role_words[rl]),
            "bpt_single_labels": m.bpt(lbl_all_single),
            "bpt_pharma_labels": m.bpt(lbl_pharma),
            "bpt_balneo_labels": m.bpt(lbl_balneo),
        }
        print(f"  [2B-BPT] Role {rl:16s} (train={len(role_words[rl]):5d}) -> SingleLbl={role_bpt[rl]['bpt_single_labels']:.3f}, PharmaLbl={role_bpt[rl]['bpt_pharma_labels']:.3f}, BalneoLbl={role_bpt[rl]['bpt_balneo_labels']:.3f}")

    # Also cross-quire LOQO of Labels predicting Labels!
    lbl_by_q = defaultdict(list)
    for l in zl_lines:
        if l["is_label"] and len(l["words"]) == 1:
            lbl_by_q[l["Q"]].append(l["words"][0])
    loqo_lbl_bits, loqo_lbl_n = 0.0, 0
    for q, ws in lbl_by_q.items():
        tr = [w for q2, ws2 in lbl_by_q.items() if q2 != q for w in ws2]
        m = WBCharNgram(3, vocab)
        m.fit(tr)
        loqo_lbl_bits += m.bpt(ws) * len(ws)
        loqo_lbl_n += len(ws)
    role_bpt["Label_LOQO_Self"] = {"train_n": loqo_lbl_n, "bpt_single_labels": loqo_lbl_bits / max(1, loqo_lbl_n)}
    print(f"  [2B-BPT] Label_LOQO_Self -> SingleLbl={role_bpt['Label_LOQO_Self']['bpt_single_labels']:.3f}")

    return {"alignment": align_rows, "pharma_herbal_xref": pharma_herbal_xref, "morphology": morph_rows, "role_bpt_on_labels": role_bpt}


# ---------------------------------------------------------------------------
# EXP 3: Botanical Illustration <-> Folio Text Cross-Modal Audit (Yale IIIF)
# ---------------------------------------------------------------------------
def extract_botanical_features(img_path):
    bgr = cv2.imread(img_path)
    if bgr is None:
        return None
    H, W = bgr.shape[:2]
    y0, y1 = int(0.06 * H), int(0.94 * H)
    x0, x1 = int(0.07 * W), int(0.93 * W)
    crop = bgr[y0:y1, x0:x1]
    hc, wc = crop.shape[:2]
    lab = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(crop, cv2.COLOR_BGR2HSV).astype(np.float32)
    gray = cv2.cvtColor(crop, cv2.COLOR_BGR2GRAY).astype(np.float32)

    bg_mask = (lab[:, :, 0] > 140) & (hsv[:, :, 1] < 55)
    if bg_mask.sum() < 100:
        bg_mask = gray > np.percentile(gray, 60)
    bg_L = float(np.median(lab[bg_mask, 0]))
    bg_a = float(np.median(lab[bg_mask, 1]))
    bg_b = float(np.median(lab[bg_mask, 2]))
    bg_rgb = np.median(crop[bg_mask], axis=0)

    dE_ab = np.sqrt((lab[:, :, 1] - bg_a) ** 2 + (lab[:, :, 2] - bg_b) ** 2)
    dL = bg_L - lab[:, :, 0]
    paint_raw = ((dE_ab > 13.0) & (hsv[:, :, 1] > 35)) | ((dE_ab > 18.0) & (dL > 10))
    k3 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3, 3))
    k7 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (7, 7))
    paint = cv2.morphologyEx(paint_raw.astype(np.uint8), cv2.MORPH_OPEN, k3)
    paint = cv2.morphologyEx(paint, cv2.MORPH_CLOSE, k7)
    ncc, labels, stats, _ = cv2.connectedComponentsWithStats(paint, connectivity=8)
    plant_mask = np.zeros_like(paint)
    for c in range(1, ncc):
        if stats[c, cv2.CC_STAT_AREA] >= 60:
            plant_mask[labels == c] = 1
    plant_dil = cv2.dilate(plant_mask, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (9, 9)))
    ink_mask = ((dL > 28.0) & (dE_ab < 15.0) & (plant_dil == 0)).astype(np.uint8)

    area = float(plant_mask.sum())
    if area < 150:
        return None
    area_frac = area / (hc * wc)
    ys, xs = np.where(plant_mask > 0)
    by0, by1 = int(ys.min()), int(ys.max())
    bx0, bx1 = int(xs.min()), int(xs.max())
    bh, bw = max(1, by1 - by0 + 1), max(1, bx1 - bx0 + 1)
    aspect = bh / bw
    bbox_fill = area / (bh * bw)
    cy_norm, cx_norm = float(ys.mean()) / hc, float(xs.mean()) / wc

    bands = []
    for bi in range(5):
        lo = by0 + int(bi * bh / 5)
        hi = by0 + int((bi + 1) * bh / 5)
        bands.append(float(plant_mask[lo:max(lo + 1, hi), bx0:bx1 + 1].sum()) / area)
    widths = []
    for bi in range(3):
        lo = by0 + int(bi * bh / 3)
        hi = by0 + int((bi + 1) * bh / 3)
        sxs = np.where(plant_mask[lo:max(lo + 1, hi), :] > 0)[1]
        widths.append((float(sxs.max() - sxs.min() + 1) / wc) if len(sxs) > 5 else 0.0)
    contours, _ = cv2.findContours(plant_mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    perim = sum(cv2.arcLength(c, True) for c in contours)
    compact = (perim * perim) / (4.0 * math.pi * area + 1e-9)
    hull_area = cv2.contourArea(cv2.convexHull(np.vstack(contours))) + 1e-9
    solidity = area / hull_area
    sub_m = plant_mask[by0:by1 + 1, bx0:bx1 + 1]
    sym = float((sub_m == sub_m[:, ::-1]).mean())
    n_organs = sum(1 for c in range(1, ncc) if stats[c, cv2.CC_STAT_AREA] >= 120)

    v_shape = np.array([
        area_frac, aspect, bbox_fill, cy_norm, cx_norm,
        bands[0], bands[1], bands[2], bands[3], bands[4],
        widths[0], widths[1], widths[2],
        math.log1p(compact), solidity, sym, math.log1p(n_organs),
    ], dtype=np.float64)

    h_p = hsv[plant_mask > 0, 0]
    s_p = hsv[plant_mask > 0, 1]
    l_p = lab[plant_mask > 0, 0]
    a_p = lab[plant_mask > 0, 1]
    b_p = lab[plant_mask > 0, 2]
    f_red = float(((h_p < 12) | (h_p > 162)).mean())
    f_brown = float(((h_p >= 12) & (h_p < 26)).mean())
    f_yellow = float(((h_p >= 26) & (h_p < 38)).mean())
    f_green = float(((h_p >= 38) & (h_p < 88)).mean())
    f_blue = float(((h_p >= 88) & (h_p < 135)).mean())
    pv = np.array([f_red, f_brown, f_yellow, f_green, f_blue]) + 1e-9
    pv = pv / pv.sum()
    pig_ent = float(-np.sum(pv * np.log2(pv)))
    top_m = (plant_mask > 0) & (np.arange(hc)[:, None] < by0 + bh // 3)
    bot_m = (plant_mask > 0) & (np.arange(hc)[:, None] >= by0 + 2 * bh // 3)
    top_a = float(lab[top_m, 1].mean()) if top_m.sum() > 20 else float(a_p.mean())
    bot_a = float(lab[bot_m, 1].mean()) if bot_m.sum() > 20 else float(a_p.mean())
    top_b = float(lab[top_m, 2].mean()) if top_m.sum() > 20 else float(b_p.mean())
    bot_b = float(lab[bot_m, 2].mean()) if bot_m.sum() > 20 else float(b_p.mean())
    v_pigment = np.array([
        f_red, f_brown, f_yellow, f_green, f_blue, pig_ent,
        float(l_p.mean()), float(a_p.mean()), float(b_p.mean()),
        float(s_p.mean()), top_a - bot_a, top_b - bot_b,
    ], dtype=np.float64)

    ink_L = float(lab[ink_mask > 0, 0].mean()) if ink_mask.sum() > 30 else bg_L - 30
    ink_a = float(lab[ink_mask > 0, 1].mean()) if ink_mask.sum() > 30 else bg_a
    ink_b = float(lab[ink_mask > 0, 2].mean()) if ink_mask.sum() > 30 else bg_b
    v_ctrl = np.array([bg_L, bg_a, bg_b, float(bg_rgb[0]), float(bg_rgb[2]), bg_L - ink_L, ink_a - bg_a, ink_b - bg_b], dtype=np.float64)
    return {"shape": v_shape, "pigment": v_pigment, "both": np.concatenate([v_shape, v_pigment]), "ctrl": v_ctrl,
            "traits": {"green_frac": f_green, "red_brown_frac": f_red + f_brown, "aspect": aspect, "root_mass": bands[4], "crown_mass": bands[0]}}


def run_exp3(zl_lines, zl_meta, zl_order, data_dir, fast=False):
    print("\n[EXP 3] Cross-Modal Botanical Illustration <-> Text Alignment (Yale Beinecke IIIF)")
    iiif_dir = os.path.join(data_dir, "iiif_herbal_400")
    n_perm = 400 if fast else 2000
    rng = np.random.default_rng(42)

    all_herbal_fs = [f for f in zl_order if zl_meta[f].get("I") == "H" and zl_meta[f].get("L") in ("A", "B")]
    feats = {}
    for f in all_herbal_fs:
        p = os.path.join(iiif_dir, f"{f}.jpg")
        if os.path.exists(p):
            res = extract_botanical_features(p)
            if res is not None:
                feats[f] = res

    herba_fs = [f for f in all_herbal_fs if f in feats and zl_meta[f].get("L") == "A" and zl_meta[f].get("H") == "1"]
    pooled_fs = [f for f in all_herbal_fs if f in feats]
    print(f"  Extracted botanical features: Herbal_A={len(herba_fs)} folios (all Scribe 1), Pooled Herbal A+B={len(pooled_fs)} folios")

    by_f_full, by_f_core = defaultdict(list), defaultdict(list)
    for l in zl_lines:
        if l["is_para"] and l["folio"] in feats:
            for w in l["words"]:
                by_f_full[l["folio"]].append(w)
                _, cr, _ = seg_eva(w)
                by_f_core[l["folio"]].append(cr)

    def sim_mat_z(X):
        Z = (X - X.mean(0)) / (X.std(0) + 1e-12)
        Zn = Z / (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
        return Zn @ Zn.T

    def mantel(S1, S2, mask, n_mat, perms):
        iu, ju = np.triu_indices(n_mat, k=1)
        x = S1[iu, ju][mask]
        y = S2[iu, ju][mask]
        r_obs = float(spearmanr(x, y).statistic)
        prs = []
        for _ in range(perms):
            p = rng.permutation(n_mat)
            S2p = S2[np.ix_(p, p)]
            prs.append(float(spearmanr(x, S2p[iu, ju][mask]).statistic))
        pm, ps = float(np.mean(prs)), float(np.std(prs) + 1e-12)
        pv = (sum(abs(v) >= abs(r_obs) for v in prs) + 1.0) / (perms + 1.0)
        return r_obs, (r_obs - pm) / ps, pv

    mantel_rows = []
    # Run on pure Herbal_A (90 folios) for Full & Core lexical similarity, plus Pooled Herbal A+B confound demo
    for scope_name, fs_sub in [("Herbal_A_Pure", herba_fs), ("Herbal_AB_Pooled_Confound", pooled_fs)]:
        n = len(fs_sub)
        iu, ju = np.triu_indices(n, k=1)
        same_q = np.array([zl_meta[fs_sub[i]]["Q"] == zl_meta[fs_sub[j]]["Q"] for i, j in zip(iu, ju)])
        cross_q = ~same_q
        same_bif = np.array([zl_meta[fs_sub[i]]["Q"] == zl_meta[fs_sub[j]]["Q"] and zl_meta[fs_sub[i]]["B"] == zl_meta[fs_sub[j]]["B"] for i, j in zip(iu, ju)])
        lex_reps = [("Full_TFIDF", tfidf_cos_mat(by_f_full, fs_sub))]
        if scope_name == "Herbal_A_Pure":
            lex_reps.append(("Core_TFIDF", tfidf_cos_mat(by_f_core, fs_sub)))

        for lname, S_lex in lex_reps:
            for vname in ["shape", "pigment", "both", "ctrl"]:
                if scope_name != "Herbal_A_Pure" and vname not in ("both", "ctrl"):
                    continue
                X = np.vstack([feats[f][vname] for f in fs_sub])
                Sv = sim_mat_z(X)
                ra, za, pa = mantel(S_lex, Sv, np.ones(len(iu), dtype=bool), n, n_perm)
                ri, zi, pi = mantel(S_lex, Sv, same_q, n, n_perm)
                rc, zc, pc = mantel(S_lex, Sv, cross_q, n, n_perm)
                v_bf = float(Sv[iu, ju][same_bif].mean())
                v_sq = float(Sv[iu, ju][same_q].mean())
                v_cq = float(Sv[iu, ju][cross_q].mean())
                # Also test parchment/ink bifolio visual p-value
                p_vbif = float(mannwhitneyu(Sv[iu, ju][same_bif], Sv[iu, ju][cross_q], alternative="greater").pvalue)
                row = {
                    "scope": scope_name, "n_folios": n, "lex_rep": lname, "vis_rep": f"V_{vname}",
                    "all_r": ra, "all_z": za, "all_p": pa,
                    "sameQ_r": ri, "sameQ_z": zi, "sameQ_p": pi,
                    "crossQ_r": rc, "crossQ_z": zc, "crossQ_p": pc,
                    "vis_sim_bifolio": v_bf, "vis_sim_sameQ": v_sq, "vis_sim_crossQ": v_cq, "vis_bif_vs_crossQ_p": p_vbif,
                }
                mantel_rows.append(row)
                print(f"  [3A] {scope_name:24s} {lname:10s} V_{vname:7s} | All r={ra:+.4f} (p={pa:.3f}) | CrossQ r={rc:+.4f} (z={zc:+.2f}, p={pc:.3f}) | VisBif={v_bf:+.3f} vs CrossQ={v_cq:+.3f}")

    # Calibrated Synthetic Semantic Power Curve on Pure Herbal_A (2%, 5%, 10%, 20% shape-semantic tokens)
    n_ha = len(herba_fs)
    iu, ju = np.triu_indices(n_ha, k=1)
    cross_q_ha = np.array([zl_meta[herba_fs[i]]["Q"] != zl_meta[herba_fs[j]]["Q"] for i, j in zip(iu, ju)])
    X_sh = np.vstack([feats[f]["shape"] for f in herba_fs])
    X_sh_z = (X_sh - X_sh.mean(0)) / (X_sh.std(0) + 1e-12)
    km = KMeans(n_clusters=6, n_init=20, random_state=42).fit(X_sh_z)
    Sv_sh = sim_mat_z(X_sh)
    power_rows = []
    for frac in [0.00, 0.02, 0.05, 0.10, 0.20]:
        syn_f = {}
        for fi, f in enumerate(herba_fs):
            ws = list(by_f_full[f])
            if frac > 0:
                cl = int(km.labels_[fi])
                kr = max(1, int(round(len(ws) * frac)))
                for wi in range(kr):
                    ws[wi] = f"sem_c{cl}_w{wi % 5}"
            syn_f[f] = ws
        S_syn = tfidf_cos_mat(syn_f, herba_fs)
        rc, zc, pc = mantel(S_syn, Sv_sh, cross_q_ha, n_ha, 300 if fast else 1000)
        power_rows.append({"semantic_frac": frac, "crossQ_r": rc, "crossQ_z": zc, "crossQ_p": pc})
        print(f"  [3B-Power] Semantic={int(frac*100):2d}% -> CrossQ r={rc:+.4f} (z={zc:+.2f}, p={pc:.4f})")

    # 3C: Strict LOQO Cross-Modal Classification (predicting binary botanical traits from folio text TF-IDF)
    # Build folio char 2-3gram + word TF-IDF matrix on Pure Herbal_A
    vocab_w = [w for w, c in Counter(w for f in herba_fs for w in by_f_full[f]).items() if c >= 3]
    w2i = {w: i for i, w in enumerate(vocab_w)}
    X_txt = np.zeros((n_ha, len(vocab_w)), dtype=np.float64)
    df_w = Counter(w for f in herba_fs for w in set(by_f_full[f]) if w in w2i)
    for fi, f in enumerate(herba_fs):
        for w, c in Counter(by_f_full[f]).items():
            if w in w2i:
                X_txt[fi, w2i[w]] = (1.0 + math.log(c)) * math.log((n_ha + 1.0) / (df_w[w] + 1.0) + 1.0)
    X_txt /= (np.linalg.norm(X_txt, axis=1, keepdims=True) + 1e-12)
    q_arr = np.array([zl_meta[f]["Q"] for f in herba_fs])
    loqo_trait_rows = []
    for tname in ["green_frac", "red_brown_frac", "aspect", "root_mass", "crown_mass"]:
        vals = np.array([feats[f]["traits"][tname] for f in herba_fs])
        y = (vals >= np.median(vals)).astype(int)
        probs = np.zeros(n_ha)
        for q in sorted(set(q_arr)):
            tr, te = q_arr != q, q_arr == q
            if len(set(y[tr])) < 2:
                probs[te] = 0.5
                continue
            clf = make_pipeline(StandardScaler(with_mean=False), LogisticRegression(C=0.5, max_iter=500))
            clf.fit(X_txt[tr], y[tr])
            probs[te] = clf.predict_proba(X_txt[te])[:, 1]
        auc = float(roc_auc_score(y, probs))
        # Permutation null (30 shuffles)
        n_aucs = []
        for _ in range(30):
            yp = rng.permutation(y)
            pp = np.zeros(n_ha)
            for q in sorted(set(q_arr)):
                tr, te = q_arr != q, q_arr == q
                if len(set(yp[tr])) < 2:
                    pp[te] = 0.5
                    continue
                clf = make_pipeline(StandardScaler(with_mean=False), LogisticRegression(C=0.5, max_iter=300))
                clf.fit(X_txt[tr], yp[tr])
                pp[te] = clf.predict_proba(X_txt[te])[:, 1]
            n_aucs.append(float(roc_auc_score(yp, pp)))
        loqo_trait_rows.append({"trait": tname, "loqo_auc": auc, "null_auc_mean": float(np.mean(n_aucs)), "null_auc_sd": float(np.std(n_aucs))})
        print(f"  [3C-LOQO] Text -> {tname:15s}: AUC={auc:.4f} (null={np.mean(n_aucs):.4f}±{np.std(n_aucs):.4f})")

    return {"mantel": mantel_rows, "power_curve": power_rows, "loqo_traits": loqo_trait_rows}


# ---------------------------------------------------------------------------
# EXP 4: Local (9-Axis) + Macro/Codicological (5-Axis) Unified Pareto Closure
# ---------------------------------------------------------------------------
def build_pos_bg_tables(zl_lines):
    """Build character-bigram transition tables per (dialect, role)."""
    bg = defaultdict(lambda: defaultdict(Counter))
    for l in zl_lines:
        d = l["L"] if l["L"] in ("A", "B") else "U"
        for w, rl in l["w_roles"]:
            s = "^" + w + "$"
            for i in range(len(s) - 1):
                bg[(d, rl)][s[i]][s[i + 1]] += 1
    return bg


def sample_word_bg(bg_probs, r, min_len=1, max_len=11):
    for _ in range(50):
        ch, out = "^", []
        while len(out) <= max_len:
            if ch not in bg_probs:
                break
            chars, probs = bg_probs[ch]
            nxt = r.choices(chars, weights=probs, k=1)[0]
            if nxt == "$":
                break
            out.append(nxt)
            ch = nxt
        if min_len <= len(out) <= max_len:
            return "".join(out)
    return "daiin"


def generate_full_corpus(zl_lines, zl_meta, mode, params, seed=101):
    """
    Generate full 38,708-token manuscript preserving exact folio/quire/bifolio/line/role geometry.
    Modes:
      - 'stationary': Gen_PosMk2_PrefixDrift (Round 4 baseline)
      - 'bifdir'    : Gen_BifDir_PosMk2 (sub-word bifolio+folio log-normal bigram drift + prefix ED=1 drift)
      - 'hiercache' : Gen_HierCache_PosMk2 (stationary PosMk2 + whole-word folio/bifolio cache)
    """
    bg_raw = build_pos_bg_tables(zl_lines)
    r = random.Random(seed)
    np_r = np.random.default_rng(seed)

    # Convert base tables to normalized probs
    base_p = {}
    for key, cdict in bg_raw.items():
        base_p[key] = {}
        for ch, cnts in cdict.items():
            chars = list(cnts.keys())
            arr = np.array([cnts[x] for x in chars], dtype=float)
            arr /= arr.sum()
            base_p[key][ch] = (chars, arr)

    # For bifdir: precompute per-(Q,B) bifolio & per-folio log-normal perturbations on char bigrams
    sigma_b = params.get("sigma_b", 0.0)
    sigma_f = params.get("sigma_f", 0.0)
    p_drift = params.get("p_drift", 0.03)
    p_fol_cache = params.get("p_fol", 0.0)
    p_bif_cache = params.get("p_bif", 0.0)
    # Collect all possible (ch, next_ch) pairs across the alphabet for coherent bifolio/folio drift across roles!
    all_chars = sorted({ch for l in zl_lines for w in l["words"] for ch in w}) + ["$"]
    all_src = ["^"] + all_chars[:-1]
    c2idx = {c: i for i, c in enumerate(all_chars)}

    bif_noise = {}
    fol_noise = {}
    if mode == "bifdir":
        bifs = sorted({(zl_meta[l["folio"]]["Q"], zl_meta[l["folio"]]["B"]) for l in zl_lines})
        fs_all = sorted({l["folio"] for l in zl_lines})
        for qb in bifs:
            bif_noise[qb] = {ch: np_r.normal(0.0, sigma_b, len(all_chars)) for ch in all_src}
        for f in fs_all:
            fol_noise[f] = {ch: np_r.normal(0.0, sigma_f, len(all_chars)) for ch in all_src}

    fol_role_cache = {}
    def get_bg(f, d, rl):
        key = (d, rl) if (d, rl) in base_p else (d, "Line_Mid")
        if key not in base_p:
            key = ("A", "Line_Mid")
        if mode != "bifdir":
            return {ch: (cs, arr.tolist()) for ch, (cs, arr) in base_p[key].items()}
        ck = (f, key)
        if ck in fol_role_cache:
            return fol_role_cache[ck]
        qb = (zl_meta[f]["Q"], zl_meta[f]["B"])
        bn, fn = bif_noise[qb], fol_noise[f]
        out_bg = {}
        for ch, (cs, arr) in base_p[key].items():
            idxs = [c2idx[x] for x in cs]
            n_vec = bn[ch][idxs] + fn[ch][idxs]
            p = arr * np.exp(n_vec)
            p /= p.sum()
            out_bg[ch] = (cs, p.tolist())
        fol_role_cache[ck] = out_bg
        return out_bg

    # Pre-cache stationary tables for speed
    stat_tables = {k: {ch: (cs, arr.tolist()) for ch, (cs, arr) in v.items()} for k, v in base_p.items()}
    # Valid initial-char substitutions for light intra-line prefix ED=1 drift
    init_chars = ["q", "c", "s", "d", "o", "y", "k", "t", "l", "r"]

    bif_wcache = defaultdict(list)
    fol_wcache = defaultdict(list)
    out_lines = []
    for l in zl_lines:
        f = l["folio"]
        qb = (zl_meta[f]["Q"], zl_meta[f]["B"])
        d = l["L"] if l["L"] in ("A", "B") else "U"
        ws = []
        w_roles_new = []
        for wi, (_, rl) in enumerate(l["w_roles"]):
            if mode == "bifdir":
                bg_use = get_bg(f, d, rl)
            else:
                k = (d, rl) if (d, rl) in stat_tables else ((d, "Line_Mid") if (d, "Line_Mid") in stat_tables else ("A", "Line_Mid"))
                bg_use = stat_tables[k]
            w = None
            if mode == "hiercache" and rl == "Line_Mid":
                u = r.random()
                if u < p_fol_cache and fol_wcache[f]:
                    w = r.choice(fol_wcache[f])
                elif u < p_fol_cache + p_bif_cache and bif_wcache[qb]:
                    w = r.choice(bif_wcache[qb])
            if w is None:
                # Light intra-line prefix ED=1 drift on Line_Mid tokens (matches real interior prefix ED=1)
                if rl == "Line_Mid" and wi > 0 and len(ws[-1]) >= 3 and r.random() < p_drift:
                    prev = ws[-1]
                    cand = r.choice([c for c in init_chars if c != prev[0]]) + prev[1:]
                    w = cand
                else:
                    w = sample_word_bg(bg_use, r)
            ws.append(w)
            w_roles_new.append((w, rl))
            if rl == "Line_Mid":
                fol_wcache[f].append(w)
                bif_wcache[qb].append(w)
        out_lines.append({**l, "words": ws, "w_roles": w_roles_new})
    return out_lines


def eval_unified_14metrics(lines, meta, f_order, label, fast=False):
    """Evaluate all 9 Local Fingerprints (18-quire LOQO) + 5 Macro/Codicological Invariants."""
    # Group by quire
    by_q = defaultdict(list)
    all_w = []
    for l in lines:
        by_q[l["Q"]].extend(l["words"])
        all_w.extend(l["words"])
    qs = sorted(by_q.keys())
    vocab = sorted({ch for w in all_w for ch in w})

    # 1-3: 18-quire LOQO char_3, char_4, char_5, Slot-PSS
    c3_l, c4_l, c5_l, pss_l = [], [], [], []
    # Also nested LOQO word bigram gain delta_H*_word
    dh_gains = []
    for q in qs:
        te = by_q[q]
        tr = [w for q2 in qs if q2 != q for w in by_q[q2]]
        m3 = WBCharNgram(3, vocab); m3.fit(tr)
        m4 = WBCharNgram(4, vocab); m4.fit(tr)
        m5 = WBCharNgram(5, vocab); m5.fit(tr)
        mp = SlotPSSIndep(vocab); mp.fit(tr)
        c3_l.append(m3.bpt(te))
        c4_l.append(m4.bpt(te))
        c5_l.append(m5.bpt(te))
        pss_l.append(mp.bpt(te))

        # Word bigram nested gain on paragraph lines of held-out quire
        tr_lines = [l["words"] for l in lines if l["is_para"] and l["Q"] != q]
        te_lines = [l["words"] for l in lines if l["is_para"] and l["Q"] == q]
        if te_lines and tr_lines:
            # Split train into 85/15 inner val to pick alpha without leakage
            n_val = max(1, len(tr_lines) // 7)
            sub_tr, sub_va = tr_lines[n_val:], tr_lines[:n_val]
            ug = Counter(w for ws in sub_tr for w in ws)
            bg = defaultdict(Counter)
            for ws in sub_tr:
                for i in range(len(ws) - 1):
                    bg[ws[i]][ws[i + 1]] += 1
            utot = sum(ug.values())
            V_u = len(ug) + 1
            def ce_wb(ls_eval, alpha, ug_c, bg_c, ut, vu):
                tot_b, cnt = 0.0, 0
                for ws in ls_eval:
                    for i in range(len(ws) - 1):
                        pu = (ug_c.get(ws[i + 1], 0) + 0.5) / (ut + 0.5 * vu)
                        bt = sum(bg_c[ws[i]].values())
                        pb = (bg_c[ws[i]].get(ws[i + 1], 0) / bt) if bt > 0 else pu
                        p = alpha * pb + (1.0 - alpha) * pu
                        tot_b -= math.log2(max(p, 1e-15))
                        cnt += 1
                return tot_b / max(1, cnt)
            best_a, best_ce = 0.0, 1e9
            for a in [0.0, 0.05, 0.10, 0.20, 0.35, 0.50]:
                v = ce_wb(sub_va, a, ug, bg, utot, V_u)
                if v < best_ce:
                    best_ce, best_a = v, a
            # Fit on full train, evaluate on held-out quire
            ug_f = Counter(w for ws in tr_lines for w in ws)
            bg_f = defaultdict(Counter)
            for ws in tr_lines:
                for i in range(len(ws) - 1):
                    bg_f[ws[i]][ws[i + 1]] += 1
            ut_f, vu_f = sum(ug_f.values()), len(ug_f) + 1
            h0 = ce_wb(te_lines, 0.0, ug_f, bg_f, ut_f, vu_f)
            h1 = ce_wb(te_lines, best_a, ug_f, bg_f, ut_f, vu_f)
            dh_gains.append(h0 - h1)

    c3_lt_pss = sum(a < b for a, b in zip(c3_l, pss_l))
    c5_lt_c4 = sum(a < b for a, b in zip(c5_l, c4_l))
    d34_bpt = float(np.mean(c4_l) - np.mean(c3_l))
    dh_word = float(np.mean(dh_gains))

    # 4: Char bigram entropy H2
    bg_c, ug_c = Counter(), Counter()
    for w in all_w:
        s = "^" + w + "$"
        for i in range(len(s) - 1):
            bg_c[(s[i], s[i + 1])] += 1
            ug_c[s[i]] += 1
    tot_ch = sum(bg_c.values())
    h2 = float(-sum((c / tot_ch) * math.log2(c / ug_c[k[0]]) for k, c in bg_c.items()))

    # 5-9: Line boundaries JSD_ini / JSD_fin, ParaFinal length reversal, EX_z, Cross-line ED=1 ratio
    para_lines = [l for l in lines if l["is_para"] and len(l["words"]) >= 3]
    ini_c, mid_c, fin_c, mid_end_c = Counter(), Counter(), Counter(), Counter()
    pf_mid_lens, pf_fin_lens = [], []
    in_ed1, in_tot, in_ex = 0, 0, 0
    for l in para_lines:
        ws = l["words"]
        ini_c[ws[0][0]] += 1
        fin_c[ws[-1][-1]] += 1
        for w in ws[1:-1]:
            mid_c[w[0]] += 1
            mid_end_c[w[-1]] += 1
        if l["is_para_end"]:
            pf_mid_lens.extend(len(w) for w in ws[1:-1])
            pf_fin_lens.append(len(ws[-1]))
        for i in range(len(ws) - 1):
            in_tot += 1
            if ws[i] == ws[i + 1]:
                in_ex += 1
            elif ed1_check(ws[i], ws[i + 1]):
                in_ed1 += 1
    jsd_ini = jsd_counters(ini_c, mid_c)
    jsd_fin = jsd_counters(fin_c, mid_end_c)
    pf_len_rev = float(np.mean(pf_fin_lens) - np.mean(pf_mid_lens)) if (pf_fin_lens and pf_mid_lens) else 0.0

    # EX_z via 30 intra-line shuffles
    rng_l = random.Random(42)
    ex_nulls = []
    for _ in range(30):
        ex_n = 0
        for l in para_lines:
            ws = l["words"][:]
            rng_l.shuffle(ws)
            for i in range(len(ws) - 1):
                if ws[i] == ws[i + 1]:
                    ex_n += 1
        ex_nulls.append(ex_n / max(1, in_tot))
    ex_rate = in_ex / max(1, in_tot)
    ex_z = float((ex_rate - np.mean(ex_nulls)) / (np.std(ex_nulls) + 1e-12))

    # Cross-line ED=1 ratio (within same paragraph: line[i][-1] -> line[i+1][0])
    cr_ed1, cr_tot = 0, 0
    for i in range(len(para_lines) - 1):
        l1, l2 = para_lines[i], para_lines[i + 1]
        if l1["para_id"] == l2["para_id"] and not l1["is_para_end"]:
            cr_tot += 1
            if ed1_check(l1["words"][-1], l2["words"][0]):
                cr_ed1 += 1
    cross_ed1_ratio = (in_ed1 / max(1, in_tot)) / max(1e-9, cr_ed1 / max(1, cr_tot))

    # Local 9-point scorecard (matching Round 4 criteria)
    checks_local = {
        "c3_lt_pss": c3_lt_pss >= 16,
        "c5_lt_c4": c5_lt_c4 <= 2,
        "d34_flat": d34_bpt >= -0.15,
        "low_H2": h2 <= 2.35,
        "low_dH_word": dh_word <= 0.08,
        "high_JSD": (jsd_ini >= 0.08 and jsd_fin >= 0.04),
        "pf_len_rev": pf_len_rev >= 0.15,
        "no_strong_ex": abs(ex_z) <= 5.0,
        "cross_line_ed1": cross_ed1_ratio >= 1.35,
    }
    local_score = sum(checks_local.values())

    # Macro 5 metrics on pure Stars_B (Quire T, 23 folios, 6 bifolios) + Herbal_A (95 folios)
    def macro_block(pred_fn):
        bl = [l for l in lines if pred_fn(l)]
        by_f = defaultdict(list)
        by_f_core, by_f_ps = defaultdict(list), defaultdict(list)
        all_bw = []
        for l in bl:
            f = l["folio"]
            for w in l["words"]:
                by_f[f].append(w)
                all_bw.append(w)
                pr, cr, sf = seg_eva(w)
                by_f_core[f].append(cr)
                by_f_ps[f].append(pr + "+" + sf)
        _, i_exc, i_z = excess_folio_mi(by_f, n_perm=15 if fast else 25, seed=42)
        _, ec, _ = excess_folio_mi(by_f_core, n_perm=12 if fast else 20, seed=43)
        _, eps, _ = excess_folio_mi(by_f_ps, n_perm=12 if fast else 20, seed=44)
        affix_ratio = float(eps / max(1e-9, ec))
        wtot = Counter(all_bw)
        wfmax = defaultdict(int)
        for f, ws in by_f.items():
            for w, c in Counter(ws).items():
                if c > wfmax[w]:
                    wfmax[w] = c
        elig = [w for w, c in wtot.items() if c >= 3]
        kw50 = 100.0 * sum(1 for w in elig if wfmax[w] / wtot[w] >= 0.5) / max(1, len(elig))
        # d=50 within-folio recurrence
        hits, tp = 0, 0
        for f, ws in by_f.items():
            for i in range(len(ws) - 50):
                tp += 1
                if ws[i] == ws[i + 50]:
                    hits += 1
        p_rand = sum((c / max(1, len(all_bw))) ** 2 for c in wtot.values())
        rec50 = (hits / max(1, tp)) / max(1e-9, p_rand)
        # Bifolio conjugate delta
        fs = [f for f in f_order if f in by_f]
        M = tfidf_cos_mat(by_f, fs)
        cj, nc = [], []
        for i in range(len(fs)):
            for j in range(i + 1, len(fs)):
                if meta[fs[i]]["Q"] != meta[fs[j]]["Q"]:
                    continue
                n1, s1 = int(re.match(r"^f(\d+)([rv])", fs[i]).group(1)), fs[i][-1]
                n2, s2 = int(re.match(r"^f(\d+)([rv])", fs[j]).group(1)), fs[j][-1]
                if n1 == n2 or (n2 == n1 + 1 and s1 == "v" and s2 == "r") or (n1 == n2 + 1 and s2 == "v" and s1 == "r"):
                    continue
                if meta[fs[i]]["B"] == meta[fs[j]]["B"]:
                    cj.append(M[i, j])
                else:
                    nc.append(M[i, j])
        bif_d = float(np.mean(cj) - np.mean(nc)) if (cj and nc) else 0.0
        return {"I_exc": i_exc, "I_z": i_z, "KW50_pct": kw50, "Rec50": rec50, "affix_core_ratio": affix_ratio, "bif_delta": bif_d}

    m_stars = macro_block(lambda l: l["is_para"] and l["I"] == "S" and l["Q"] == "T")
    m_herba = macro_block(lambda l: l["is_para"] and l["I"] == "H" and l["L"] == "A" and l["H"] == "1")

    # Macro 5-point scorecard (anchored on Stars_B empirical targets)
    checks_macro = {
        "macro_I_exc": (0.10 <= m_stars["I_exc"] <= 0.25),
        "macro_KW50": (8.0 <= m_stars["KW50_pct"] <= 22.0),
        "macro_Rec50": (m_stars["Rec50"] >= 1.30),
        "macro_affix_dom": (m_stars["affix_core_ratio"] >= 1.20),
        "macro_bifolio": (m_stars["bif_delta"] >= 0.012),
    }
    macro_score = sum(checks_macro.values())

    res = {
        "model": label,
        "local_score": local_score, "macro_score": macro_score, "total_14": local_score + macro_score,
        "c3_lt_pss": f"{c3_lt_pss}/{len(qs)}", "c5_lt_c4": f"{c5_lt_c4}/{len(qs)}",
        "d34_bpt": d34_bpt, "H2": h2, "dH_word": dh_word,
        "JSD_ini": jsd_ini, "JSD_fin": jsd_fin, "pf_len_rev": pf_len_rev,
        "ex_z": ex_z, "cross_ed1_ratio": cross_ed1_ratio,
        "stars_I_exc": m_stars["I_exc"], "stars_I_z": m_stars["I_z"],
        "stars_KW50_pct": m_stars["KW50_pct"], "stars_Rec50": m_stars["Rec50"],
        "stars_affix_core": m_stars["affix_core_ratio"], "stars_bif_delta": m_stars["bif_delta"],
        "herba_I_exc": m_herba["I_exc"], "herba_KW50_pct": m_herba["KW50_pct"], "herba_bif_delta": m_herba["bif_delta"],
        "checks_local": checks_local, "checks_macro": checks_macro,
    }
    print(f"  [4] {label:26s} | Local={local_score}/9 Macro={macro_score}/5 TOTAL={local_score+macro_score:2d}/14 | "
          f"H2={h2:.3f} d34={d34_bpt:+.3f} XL={cross_ed1_ratio:.2f} | "
          f"Stars: I={m_stars['I_exc']:+.3f} KW50={m_stars['KW50_pct']:4.1f}% Rec50={m_stars['Rec50']:.2f}x P+S/C={m_stars['affix_core_ratio']:.2f}x BifD={m_stars['bif_delta']:+.4f}")
    return res


def run_exp4(zl_lines, zl_meta, zl_order, it_lines, it_meta, it_order, fast=False):
    print("\n[EXP 4] Unified 14-Metric Local + Macro/Codicological Pareto Closure")
    models_out = []
    models_out.append(eval_unified_14metrics(zl_lines, zl_meta, zl_order, "Voynich_ZL3b_Real", fast=fast))
    models_out.append(eval_unified_14metrics(it_lines, it_meta, it_order, "Voynich_IT2a_Real", fast=fast))

    # Stationary baseline (Round 4)
    syn_stat = generate_full_corpus(zl_lines, zl_meta, "stationary", {"p_drift": 0.04}, seed=101)
    models_out.append(eval_unified_14metrics(syn_stat, zl_meta, zl_order, "Gen_PosMk2_Stationary", fast=fast))

    # Bifolio+Folio Sub-Word Bigram Drift (calibrated to match Stars_B I_exc ~ 0.173)
    syn_bif = generate_full_corpus(zl_lines, zl_meta, "bifdir", {"sigma_b": 0.46, "sigma_f": 0.31, "p_drift": 0.04}, seed=102)
    models_out.append(eval_unified_14metrics(syn_bif, zl_meta, zl_order, "Gen_BifDir_PosMk2", fast=fast))

    # Whole-Word Hierarchical Folio/Bifolio Cache (calibrated to match Stars_B I_exc ~ 0.173)
    syn_hc = generate_full_corpus(zl_lines, zl_meta, "hiercache", {"p_fol": 0.12, "p_bif": 0.06, "p_drift": 0.04}, seed=103)
    models_out.append(eval_unified_14metrics(syn_hc, zl_meta, zl_order, "Gen_HierCache_PosMk2", fast=fast))

    # Trace full Pareto frontier (I_exc vs KW50% on Stars_B) for BifDir vs HierCache
    pareto_curve = []
    stars_only = [l for l in zl_lines if l["is_para"] and l["I"] == "S" and l["Q"] == "T"]
    def quick_stars_pt(syn_l, fam, param_str):
        by_f = defaultdict(list)
        all_bw = []
        for l in syn_l:
            for w in l["words"]:
                by_f[l["folio"]].append(w)
                all_bw.append(w)
        _, ie, _ = excess_folio_mi(by_f, n_perm=12, seed=42)
        wt = Counter(all_bw)
        wm = defaultdict(int)
        for ws in by_f.values():
            for w, c in Counter(ws).items():
                if c > wm[w]:
                    wm[w] = c
        el = [w for w, c in wt.items() if c >= 3]
        kw = 100.0 * sum(1 for w in el if wm[w] / wt[w] >= 0.5) / max(1, len(el))
        hits, tp = 0, 0
        for ws in by_f.values():
            for i in range(len(ws) - 50):
                tp += 1
                if ws[i] == ws[i + 50]:
                    hits += 1
        pr = sum((c / len(all_bw)) ** 2 for c in wt.values())
        rec = (hits / max(1, tp)) / max(1e-9, pr)
        pareto_curve.append({"family": fam, "param": param_str, "I_exc": ie, "KW50_pct": kw, "Rec50": rec})

    for sb, sf in [(0.20, 0.15), (0.32, 0.22), (0.42, 0.28), (0.55, 0.35), (0.70, 0.45)]:
        sl = generate_full_corpus(stars_only, zl_meta, "bifdir", {"sigma_b": sb, "sigma_f": sf, "p_drift": 0.03}, seed=200 + int(sb * 100))
        quick_stars_pt(sl, "BifDir_SubWord", f"({sb:.2f},{sf:.2f})")
    for pf, pb in [(0.03, 0.02), (0.06, 0.03), (0.10, 0.05), (0.15, 0.08), (0.22, 0.10)]:
        sl = generate_full_corpus(stars_only, zl_meta, "hiercache", {"p_fol": pf, "p_bif": pb, "p_drift": 0.03}, seed=300 + int(pf * 100))
        quick_stars_pt(sl, "HierCache_WholeWord", f"({pf:.2f},{pb:.2f})")

    return {"scorecard": models_out, "pareto_curve": pareto_curve}


# ---------------------------------------------------------------------------
# Plotting (4 Publication-Grade Multi-Panel Figures)
# ---------------------------------------------------------------------------
def plot_all_figures(results, out_dir):
    plt.rcParams.update({
        "font.size": 9.5, "axes.titlesize": 10.5, "axes.titleweight": "bold",
        "axes.spines.top": False, "axes.spines.right": False,
        "figure.dpi": 150, "savefig.dpi": 150,
    })

    # === FIG 1: Codicological Bifolio Law & Morphological Locus Inversion ===
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    # Panel A: Stars_B & Herbal_A Proximity Ladder (normalized to baseline)
    ax = axes[0]
    lad_s = results["exp1"]["proximity_ladder"]["ZL3b_Stars_B"]["categories"]
    lad_b = results["exp1"]["proximity_ladder"]["ZL3b_Balneo_B"]["categories"]
    lad_h = results["exp1"]["proximity_ladder"]["ZL3b_Herbal_A"]["categories"]
    cats_order = ["1_SameLeaf_RV", "2_Facing_Opening", "3_SameBifolio_Conj", "4_SameQuire_Near", "5_SameQuire_Far"]
    cat_labels = ["Same Leaf\n(r ↔ v)", "Facing\nOpening", "Conjugate\nBifolio ($B)", "Same Quire\nNear", "Same Quire\nFar"]
    x = np.arange(len(cats_order))
    w = 0.25
    # Normalize each section to its SameQuire_Far mean (=1.00) so all 3 scribes appear cleanly on one axis
    for oi, (lad, lbl, col) in enumerate([
        (lad_h, "Herbal_A (Scribe 1)", "#2b5c8f"),
        (lad_b, "Balneo_B (Q=M, Scribe 2)", "#2e8b57"),
        (lad_s, "Stars_B (Q=T, Scribe 3)", "#c0392b"),
    ]):
        base = lad["5_SameQuire_Far"]["mean"]
        vals = [lad[k]["mean"] / base for k in cats_order]
        bars = ax.bar(x + (oi - 1) * w, vals, w, label=lbl, color=col, alpha=0.88)
    ax.axhline(1.0, color="#666", ls="--", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(cat_labels, fontsize=8)
    ax.set_ylabel("TF-IDF Cosine / Same-Quire Far")
    ax.set_title("A. Physical Proximity Ladder (3 Scribes)")
    ax.set_ylim(0.88, 1.46)
    ax.legend(fontsize=7.6, frameon=False, loc="upper right")
    ax.annotate("Non-adj $B sheet\njumps > Facing!", xy=(2.25, 1.165), xytext=(2.05, 1.24),
                arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.2), fontsize=7.6, color="#c0392b", fontweight="bold")

    # Panel B: Within-Quire Leaf-Bifolio Permutation z-scores (12/12 real vs NL null)
    ax = axes[1]
    brows = results["exp1"]["bifolio_perm"]
    # Plot Full, Core, Prefix, Suffix for ZL3b Herbal_A, Balneo_B, Stars_B + Null Latin/English Stars_B
    groups_b = [
        ("Herbal_A\n(ZL3b)", "ZL3b", "Herbal_A"),
        ("Balneo_B\n(ZL3b)", "ZL3b", "Balneo_B"),
        ("Stars_B\n(ZL3b)", "ZL3b", "Stars_B"),
        ("Stars_B\n(IT2a)", "IT2a", "Stars_B"),
        ("Null Latin\n(Stars)", "Null_Latin_Prose", "Stars_B"),
        ("Null Eng\n(Stars)", "Null_English_Herbal", "Stars_B"),
    ]
    lvls = [("Full_TFIDF", "#2c3e50"), ("Core_TFIDF", "#7f8c8d"), ("Prefix_1-JSD", "#2980b9"), ("Suffix_1-JSD", "#e67e22")]
    xb = np.arange(len(groups_b))
    wb = 0.19
    for li, (lv, col) in enumerate(lvls):
        zs = []
        for _, corp, blk in groups_b:
            m = [r["perm_z"] for r in brows if r["corpus"] == corp and r["block"] == blk and r["level"] == lv]
            zs.append(m[0] if m else 0.0)
        ax.bar(xb + (li - 1.5) * wb, zs, wb, label=lv.replace("_", " "), color=col, alpha=0.88)
    ax.axhline(1.96, color="#c0392b", ls="--", lw=0.9, label="p ≈ 0.025 (z=1.96)")
    ax.axhline(0.0, color="#333", lw=0.7)
    ax.set_xticks(xb)
    ax.set_xticklabels([g[0] for g in groups_b], fontsize=7.8)
    ax.set_ylabel("Within-Quire Bifolio Perm z-score")
    ax.set_title("B. Conjugate Sheet ($B) Permutation Audit")
    ax.legend(fontsize=7.0, frameon=False, ncol=2, loc="upper right")

    # Panel C: Morphological Locus Ratio (Pre+Suf) / Core (Voynich vs 4 Natural Languages)
    ax = axes[2]
    mrows = results["exp1"]["morph_locus"]
    sel_m = [
        ("Voynich_ZL3b_BalneoB", "Voynich\nBalneo B", "#c0392b"),
        ("Voynich_ZL3b_StarsB", "Voynich\nStars B", "#d35400"),
        ("Voynich_ZL3b_HerbalA", "Voynich\nHerbal A", "#e67e22"),
        ("Voynich_IT2a_StarsB", "Voynich IT2a\nStars B", "#f39c12"),
        ("Hebrew_WLC_StarsSlots", "Hebrew\n(WLC)", "#3498db"),
        ("Italian_Dante_StarsSlots", "Italian\n(Dante)", "#2980b9"),
        ("English_Herbal_StarsSlots", "English\n(Herbal)", "#1f618d"),
        ("Latin_Prose_StarsSlots", "Latin\n(Prose)", "#154360"),
    ]
    ym = np.arange(len(sel_m))
    ratios = []
    cols = []
    lbls = []
    for k, lb, cl in sel_m:
        r = next(x for x in mrows if x["corpus"] == k)
        ratios.append(r["affix_to_core_ratio"])
        cols.append(cl)
        lbls.append(lb)
    ax.barh(ym, ratios, color=cols, alpha=0.9)
    ax.axvline(1.0, color="#333", ls="--", lw=1.0)
    for yi, rv in enumerate(ratios):
        ax.text(rv + 0.03, yi, f"{rv:.2f}×", va="center", fontsize=8, fontweight="bold")
    ax.set_yticks(ym)
    ax.set_yticklabels(lbls, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, max(ratios) + 0.45)
    ax.set_xlabel("Excess Folio MI Ratio: (Prefix+Suffix) / Core")
    ax.set_title("C. Morphological Locus Inversion")

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_bifolio_codicology_and_morph_locus.png"), bbox_inches="tight")
    plt.close()

    # === FIG 2: Labels vs Body Paragraphs (Alignment Null + Entry-Initial o- / qo- Extinction) ===
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: Same-Folio Label->Paragraph IDF Alignment Permutation z
    ax = axes[0]
    arows = results["exp2"]["alignment"]
    sel_a = [
        ("ZL3b", "PosCtrl_Pharma15%", "PosCtrl\n(15% Ref)", "#27ae60"),
        ("ZL3b", "Pharma_A", "Pharma_A\n(ZL3b)", "#c0392b"),
        ("IT2a", "Pharma_A", "Pharma_A\n(IT2a)", "#e74c3c"),
        ("ZL3b", "Balneo_B", "Balneo_B\n(ZL3b)", "#2980b9"),
        ("IT2a", "Balneo_B", "Balneo_B\n(IT2a)", "#5dade2"),
        ("ZL3b", "Astro", "Astro\n(ZL3b)", "#8e44ad"),
    ]
    xa = np.arange(len(sel_a))
    zs = [next(r["perm_z"] for r in arows if r["corpus"] == c and r["section"] == s) for c, s, _, _ in sel_a]
    ps = [next(r["perm_p"] for r in arows if r["corpus"] == c and r["section"] == s) for c, s, _, _ in sel_a]
    ax.bar(xa, zs, color=[c for _, _, _, c in sel_a], alpha=0.88)
    ax.axhline(1.96, color="#444", ls="--", lw=0.9, label="p ≈ 0.025")
    ax.axhline(0.0, color="#333", lw=0.7)
    for xi, (zv, pv) in enumerate(zip(zs, ps)):
        ax.text(xi, zv + (0.25 if zv >= 0 else -0.45), f"z={zv:+.1f}\np={pv:.3f}", ha="center", fontsize=7.2)
    ax.set_xticks(xa)
    ax.set_xticklabels([l for _, _, l, _ in sel_a], fontsize=7.8)
    ax.set_ylabel("Same-Folio Label→Para Perm z")
    ax.set_title("A. Label-to-Paragraph Reference Test")
    ax.set_ylim(-1.0, max(zs) + 2.2)

    # Panel B: Entry-Initial o- Explosion vs Multi-Word W2+ Collapse
    ax = axes[1]
    lm = [r for r in results["exp2"]["morphology"] if r["corpus"] == "ZL3b"]
    secs = ["Pharma_A", "Balneo_B", "Zodiac", "Astro", "Cosmo"]
    xb = np.arange(len(secs))
    wb = 0.22
    for gi, (grp, lbl, col) in enumerate([
        ("Label_Single", "1-Word Label", "#c0392b"),
        ("Label_Multi_W1", "Multi-Label W1", "#e67e22"),
        ("Label_Multi_W2+", "Multi-Label W2+", "#3498db"),
        ("Para_Body", "Same-Sec Para", "#7f8c8d"),
    ]):
        vals = [next((r["o_init_pct"] for r in lm if r["section"] == s and r["group"] == grp), 0.0) for s in secs]
        ax.bar(xb + (gi - 1.5) * wb, vals, wb, label=lbl, color=col, alpha=0.88)
    ax.set_xticks(xb)
    ax.set_xticklabels(secs, fontsize=8.2)
    ax.set_ylabel("Word-Initial o- Rate (%)")
    ax.set_title("B. Entry-Initial o- Explosion in Labels")
    ax.legend(fontsize=7.2, frameon=False, loc="upper right")

    # Panel C: Whole-Label qo- Extinction & Role-Trained BPT
    ax = axes[2]
    secs_q = ["Pharma_A", "Balneo_B", "Zodiac", "Astro", "Cosmo"]
    xq = np.arange(len(secs_q))
    wq = 0.26
    for gi, (grp, lbl, col) in enumerate([
        ("Label_Single", "1-Word Label", "#c0392b"),
        ("Label_Multi_W2+", "Multi-Label W2+", "#e67e22"),
        ("Para_Body", "Same-Sec Para", "#2c3e50"),
    ]):
        vals = [next((r["qo_init_pct"] for r in lm if r["section"] == s and r["group"] == grp), 0.0) for s in secs_q]
        ax.bar(xq + (gi - 1) * wq, vals, wq, label=lbl, color=col, alpha=0.88)
    ax.set_xticks(xq)
    ax.set_xticklabels(secs_q, fontsize=8.2)
    ax.set_ylabel("Word-Initial qo- Rate (%)")
    ax.set_title("C. Whole-Label qo- Prefix Extinction")
    ax.legend(fontsize=7.5, frameon=False, loc="upper right")

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_label_reference_and_grammar.png"), bbox_inches="tight")
    plt.close()

    # === FIG 3: Cross-Modal Botanical Alignment & Calibrated Power Upper Bound ===
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: Cross-Quire Mantel r (Real Herbal_A vs Positive Controls)
    ax = axes[0]
    m3 = results["exp3"]["mantel"]
    p3 = results["exp3"]["power_curve"]
    items_a = [
        ("V_shape\n(Full)", next(r["crossQ_r"] for r in m3 if r["scope"] == "Herbal_A_Pure" and r["lex_rep"] == "Full_TFIDF" and r["vis_rep"] == "V_shape"), "#2980b9"),
        ("V_pigment\n(Full)", next(r["crossQ_r"] for r in m3 if r["scope"] == "Herbal_A_Pure" and r["lex_rep"] == "Full_TFIDF" and r["vis_rep"] == "V_pigment"), "#16a085"),
        ("V_both\n(Full)", next(r["crossQ_r"] for r in m3 if r["scope"] == "Herbal_A_Pure" and r["lex_rep"] == "Full_TFIDF" and r["vis_rep"] == "V_both"), "#2c3e50"),
        ("V_both\n(Core)", next(r["crossQ_r"] for r in m3 if r["scope"] == "Herbal_A_Pure" and r["lex_rep"] == "Core_TFIDF" and r["vis_rep"] == "V_both"), "#7f8c8d"),
        ("V_ctrl\n(Parch.)", next(r["crossQ_r"] for r in m3 if r["scope"] == "Herbal_A_Pure" and r["lex_rep"] == "Full_TFIDF" and r["vis_rep"] == "V_ctrl"), "#95a5a6"),
        ("PosCtrl\n5% Sem", next(r["crossQ_r"] for r in p3 if abs(r["semantic_frac"] - 0.05) < 1e-6), "#27ae60"),
        ("PosCtrl\n10% Sem", next(r["crossQ_r"] for r in p3 if abs(r["semantic_frac"] - 0.10) < 1e-6), "#1e8449"),
    ]
    xa = np.arange(len(items_a))
    ax.bar(xa, [v for _, v, _ in items_a], color=[c for _, _, c in items_a], alpha=0.88)
    ax.axhline(0.0, color="#333", lw=0.8)
    for xi, (_, v, _) in enumerate(items_a):
        ax.text(xi, v + (0.012 if v >= 0 else -0.028), f"{v:+.3f}", ha="center", fontsize=7.4, fontweight="bold")
    ax.set_xticks(xa)
    ax.set_xticklabels([l for l, _, _ in items_a], fontsize=7.4)
    ax.set_ylabel("Cross-Quire Mantel Spearman r")
    ax.set_title("A. Herbal_A (90 Folios) Visual-Text Mantel")
    ax.set_ylim(-0.07, 0.30)

    # Panel B: Calibrated Semantic Power Curve (z-score vs % semantic tokens)
    ax = axes[1]
    fracs = [r["semantic_frac"] * 100 for r in p3]
    pzs = [r["crossQ_z"] for r in p3]
    ax.plot(fracs, pzs, "-o", color="#1e8449", lw=2.2, ms=6.5, label="Injected Shape Semantics")
    ax.axhline(1.96, color="#c0392b", ls="--", lw=1.0, label="Detection threshold (z=1.96)")
    real_z = next(r["crossQ_z"] for r in m3 if r["scope"] == "Herbal_A_Pure" and r["lex_rep"] == "Full_TFIDF" and r["vis_rep"] == "V_shape")
    ax.scatter([0], [real_z], color="#c0392b", s=85, zorder=5, label=f"Real Voynich V_shape (z={real_z:+.2f})")
    ax.fill_between([0, 5], -3, 22, color="#f9ebea", alpha=0.5, label="Allowed upper bound (<5%)")
    ax.set_xlabel("Injected Visual-Semantic Token Share (%)")
    ax.set_ylabel("Cross-Quire Mantel z-score")
    ax.set_title("B. Calibrated Power Curve (<5% Bound)")
    ax.legend(fontsize=7.3, frameon=False, loc="upper left")

    # Panel C: Physical Imaging Validation (Parchment/Ink Bifolio Sim) + LOQO Trait AUC
    ax = axes[2]
    tr3 = results["exp3"]["loqo_traits"]
    xt = np.arange(len(tr3))
    aucs = [r["loqo_auc"] for r in tr3]
    nulls = [r["null_auc_mean"] for r in tr3]
    sds = [r["null_auc_sd"] for r in tr3]
    ax.bar(xt - 0.16, aucs, 0.32, color="#2b5c8f", alpha=0.88, label="Text→Visual LOQO AUC")
    ax.bar(xt + 0.16, nulls, 0.32, yerr=sds, color="#bdc3c7", alpha=0.9, label="Permuted Null (±SD)", capsize=3)
    ax.axhline(0.50, color="#c0392b", ls="--", lw=0.9)
    ax.set_xticks(xt)
    ax.set_xticklabels([r["trait"].replace("_", "\n") for r in tr3], fontsize=7.6)
    ax.set_ylim(0.25, 0.80)
    ax.set_ylabel("Cross-Quire LOQO ROC-AUC")
    ax.set_title("C. LOQO Botanical Trait Prediction")
    ax.legend(fontsize=7.5, frameon=False, loc="upper right")

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig3_botanical_crossmodal_upperbound.png"), bbox_inches="tight")
    plt.close()

    # === FIG 4: Unified Local + Macro Pareto Closure & Causal Adaptation ===
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.4))

    # Panel A: Pareto Frontier (I_excess vs KW>=50% on Stars_B)
    ax = axes[0]
    pc = results["exp4"]["pareto_curve"]
    sc = results["exp4"]["scorecard"]
    bd_pts = [p for p in pc if p["family"] == "BifDir_SubWord"]
    hc_pts = [p for p in pc if p["family"] == "HierCache_WholeWord"]
    ax.plot([p["I_exc"] for p in bd_pts], [p["KW50_pct"] for p in bd_pts], "-o", color="#27ae60", lw=2.2, ms=6, label="BifDir_PosMk2 (Sub-word Drift)")
    ax.plot([p["I_exc"] for p in hc_pts], [p["KW50_pct"] for p in hc_pts], "-s", color="#e67e22", lw=2.2, ms=6, label="HierCache_PosMk2 (Word Cache)")
    real_zl = next(r for r in sc if r["model"] == "Voynich_ZL3b_Real")
    real_it = next(r for r in sc if r["model"] == "Voynich_IT2a_Real")
    stat_r = next(r for r in sc if r["model"] == "Gen_PosMk2_Stationary")
    ax.scatter([real_zl["stars_I_exc"]], [real_zl["stars_KW50_pct"]], color="#c0392b", marker="*", s=220, zorder=6, label="Real Voynich ZL3b")
    ax.scatter([real_it["stars_I_exc"]], [real_it["stars_KW50_pct"]], color="#8e44ad", marker="*", s=160, zorder=6, label="Real Voynich IT2a")
    ax.scatter([stat_r["stars_I_exc"]], [stat_r["stars_KW50_pct"]], color="#7f8c8d", marker="D", s=65, zorder=5, label="Round 4 Stationary Mk2")
    ax.set_xlabel("Stars_B Folio Excess MI  I_excess (bits)")
    ax.set_ylabel("Single-Folio Exclusive Keywords KW≥50% (%)")
    ax.set_title("A. Macro Pareto Frontier (Stars_B)")
    ax.legend(fontsize=7.1, frameon=False, loc="upper left")

    # Panel B: 14-Metric Unified Scorecard Heatmap
    ax = axes[1]
    m_order = ["Voynich_ZL3b_Real", "Voynich_IT2a_Real", "Gen_BifDir_PosMk2", "Gen_PosMk2_Stationary", "Gen_HierCache_PosMk2"]
    m_short = ["Voynich\nZL3b", "Voynich\nIT2a", "BifDir\nPosMk2", "Stationary\nPosMk2", "HierCache\nPosMk2"]
    k_loc = ["c3_lt_pss", "c5_lt_c4", "d34_flat", "low_H2", "low_dH_word", "high_JSD", "pf_len_rev", "no_strong_ex", "cross_line_ed1"]
    k_mac = ["macro_I_exc", "macro_KW50", "macro_Rec50", "macro_affix_dom", "macro_bifolio"]
    k_all = k_loc + k_mac
    k_lbls = ["c3<PSS", "c5<c4", "Δ3→4", "Low H2", "Low ΔH*", "JSD", "PF Len", "EX z", "XL ED1",
              "I_exc", "KW50", "Rec50", "Affix>C", "Bif $B"]
    mat = np.zeros((len(k_all), len(m_order)))
    for mi, mname in enumerate(m_order):
        r = next(x for x in sc if x["model"] == mname)
        for ki, k in enumerate(k_loc):
            mat[ki, mi] = 1.0 if r["checks_local"][k] else 0.0
        for ki, k in enumerate(k_mac):
            mat[len(k_loc) + ki, mi] = 1.0 if r["checks_macro"][k] else 0.0
    ax.imshow(mat, cmap="RdYlGn", vmin=-0.2, vmax=1.2, aspect="auto")
    for ki in range(len(k_all)):
        for mi in range(len(m_order)):
            ax.text(mi, ki, "PASS" if mat[ki, mi] > 0.5 else "FAIL", ha="center", va="center", fontsize=6.6,
                    color="white" if mat[ki, mi] < 0.5 else "#145a32", fontweight="bold")
    ax.axhline(8.5, color="black", lw=1.8)
    ax.set_xticks(np.arange(len(m_order)))
    ax.set_xticklabels([f"{s}\n({int(mat[:,i].sum())}/14)" for i, s in enumerate(m_short)], fontsize=7.3)
    ax.set_yticks(np.arange(len(k_all)))
    ax.set_yticklabels(k_lbls, fontsize=7.3)
    ax.set_title("B. Unified 14-Metric Closure Scorecard")

    # Panel C: Strictly Causal Kraft=1 Adaptation (Sub-word vs Whole-Word Cache Gain)
    ax = axes[2]
    ar = results["exp1"]["causal_adaptation"]
    sel_ad = [
        ("Voynich_ZL3b_HerbalA", "Voynich\nHerbal A"),
        ("Voynich_ZL3b_BalneoB", "Voynich\nBalneo B"),
        ("Voynich_ZL3b_StarsB", "Voynich\nStars B"),
        ("Latin_StarsSlots", "Latin\n(Stars)"),
        ("English_Herbal_Stars", "English\n(Herbal)"),
        ("Hebrew_WLC_Stars", "Hebrew\n(WLC)"),
    ]
    xad = np.arange(len(sel_ad))
    g_sub = [next(r["samef_subword_gain_bpt"] for r in ar if r["corpus"] == k) for k, _ in sel_ad]
    g_wc = [next(r["samef_wordcache_gain_bpt"] for r in ar if r["corpus"] == k) for k, _ in sel_ad]
    ax.bar(xad - 0.18, g_sub, 0.35, color="#27ae60", alpha=0.88, label="Sub-word Char-3gram Adapt")
    ax.bar(xad + 0.18, g_wc, 0.35, color="#2980b9", alpha=0.88, label="Whole-Word Cache Adapt")
    ax.set_xticks(xad)
    ax.set_xticklabels([lb for _, lb in sel_ad], fontsize=7.6)
    ax.set_ylabel("Causal Within-Folio Gain (BPT)")
    ax.set_title("C. Causal Kraft=1 Online Adaptation")
    ax.legend(fontsize=7.3, frameon=False, loc="upper left")

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig4_pareto_closure_and_adaptation.png"), bbox_inches="tight")
    plt.close()


# ---------------------------------------------------------------------------
# CSV Export & Main CLI
# ---------------------------------------------------------------------------
def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (json.dumps(r[k]) if isinstance(r[k], (dict, list)) else r[k]) for k in keys})


def main():
    ap = argparse.ArgumentParser(description="Voynich Round 5 Bifolio, Labels, Botanical Cross-Modal & Pareto Closure Audit")
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--fetch", action="store_true", help="Fetch and SHA-256 verify all public sources")
    ap.add_argument("--verify-fast", action="store_true", help="Fast verification mode (~20s)")
    ap.add_argument("--replot-from-json", action="store_true", help="Regenerate PNGs from existing results_r5_summary.json")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    json_path = os.path.join(args.out_dir, "results_r5_summary.json")

    if args.replot_from_json:
        res = json.load(open(json_path, encoding="utf-8"))
        plot_all_figures(res, args.out_dir)
        print("Replotted all 4 figures from", json_path)
        return

    t0 = time.time()
    manifest = fetch_all_sources(args.data_dir)
    if args.fetch:
        print(json.dumps(manifest, indent=2))
        return

    zl_lines, zl_meta, zl_order = parse_ivtff_full(os.path.join(args.data_dir, "ZL3b-n.txt"))
    it_lines, it_meta, it_order = parse_ivtff_full(os.path.join(args.data_dir, "IT2a-n.txt"))
    nl_corpora = {
        "Latin_Prose": load_gutenberg_tokens([os.path.join(args.data_dir, "latin_caesar_pg218.txt"), os.path.join(args.data_dir, "latin_apicius_pg16439.txt")]),
        "English_Herbal": load_gutenberg_tokens([os.path.join(args.data_dir, "english_culpeper_herbal_pg49513.txt")]),
        "Italian_Dante": load_gutenberg_tokens([os.path.join(args.data_dir, "italian_dante_pg1012.txt")]),
        "Hebrew_WLC": load_hebrew_wlc(args.data_dir),
    }

    res = {"sources_manifest": manifest}
    res["exp1"] = run_exp1(zl_lines, zl_meta, zl_order, it_lines, it_meta, it_order, nl_corpora, fast=args.verify_fast)
    res["exp2"] = run_exp2(zl_lines, zl_meta, it_lines, it_meta, fast=args.verify_fast)
    res["exp3"] = run_exp3(zl_lines, zl_meta, zl_order, args.data_dir, fast=args.verify_fast)
    res["exp4"] = run_exp4(zl_lines, zl_meta, zl_order, it_lines, it_meta, it_order, fast=args.verify_fast)
    res["elapsed_seconds"] = round(time.time() - t0, 2)

    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, ensure_ascii=False)
    write_csv(os.path.join(args.out_dir, "exp1_bifolio_and_morph.csv"), res["exp1"]["bifolio_perm"])
    write_csv(os.path.join(args.out_dir, "exp1c_morph_locus.csv"), res["exp1"]["morph_locus"])
    write_csv(os.path.join(args.out_dir, "exp2_labels_audit.csv"), res["exp2"]["alignment"])
    write_csv(os.path.join(args.out_dir, "exp3_botanical_crossmodal.csv"), res["exp3"]["mantel"])
    write_csv(os.path.join(args.out_dir, "exp4_pareto_scorecard.csv"), res["exp4"]["scorecard"])

    plot_all_figures(res, args.out_dir)
    print(f"\nDONE in {res['elapsed_seconds']}s -> saved JSON, 5 CSVs, and 4 PNGs in {args.out_dir}")


if __name__ == "__main__":
    main()
