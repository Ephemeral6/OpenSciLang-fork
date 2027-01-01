#!/usr/bin/env python3
"""
Voynich Manuscript B-Track Round 1 Audit:
Historical Generative Mechanisms Pareto Frontier & Yale MS 408 Cross-Section Visual Paleography
================================================================================================

Four orthogonal, fully reproducible experiments with deterministic code referees and strict
positive/negative controls:

  Exp 1 : Full-Fidelity Historical Mechanism Audit & Quantitative Pareto Error Frontier.
          Benchmarks the ACTUAL published Greshko (2025) Naibbe Cipher (naibbe_tables.csv +
          official Pliny Naturalis Historia ciphertext), steel-manned Bifolio-Keyed &
          Line-Position-Biased Naibbe (Dante 14c Italian & Caesar/Apicius Latin), Word-Preserving
          Bifolio-Keyed Syllabic Cipher, Cappelli Medieval Latin Abbreviation + Bifolio Drift,
          ACTUAL published Timm-Schinner (2020) Self-Citation output (zero-wrap matched 10,428-tok
          6-bifolio arena), Bifolio-Sheet-Memory Timm-Schinner sweep, and 2D Sliding Rugg (2004)
          Cardan Grille with Bifolio Switching on a 16-Quire LOQO + exact Kraft=1 Causal Adaptation
          (Sub|W vs W|Sub) + Codicological Bifolio referee.

  Exp 2 : Cross-Section Multi-Scribe Visual Paleography across 181 Yale Beinecke MS 408 IIIF
          scans (500 px, clean Gaussian local background, strictly illustration-masked), doubling
          Hand 4 coverage to 8 Astro/Zodiac canvases (Quires I-L). Tests 5-Scribe Visual LOQO
          (17 quires), Zero-Shot Herbal -> Non-Herbal Scribe Transfer (Balneo H2 vs Pharma H1),
          and Currier-B-Only Hand 2 vs Hand 3 transfer (exposing the parchment/layout confound).

  Exp 3 : Physical Sitting (Parchment / Ink Batch / Line Pitch / Quill Slant HOG) vs Textual
          Subword Bifolio Coupling across 3 Clean Single-Scribe Blocks (Herbal_A H1, Balneo_B H2,
          Stars_B H3) via 1,000-permutation within-quire matrix Mantel tests and 3-PC out-of-fold
          EVA unigram residualization, exposing the "Glyph-Inventory HOG Leakage Trap".

  Exp 4 : High-Resolution (900 px) Non-Herbal Multimodal Visual-Text Alignment:
          4A: Quire T (Stars/Recipes, 23 folios) Red-Anchor marginal star lock -> 193 y-aligned
              Red-Filled vs Plain/Open star paragraphs, decorative spatial alternation test, and
              innermost bifolio B=6 orphan-star decoupling.
          4B: Quire M (Balneo, 19 folios) green-vs-blue water pool pigment Mantel & bifolio test.

Usage:
  python voynich_b1_mechanisms_paleography_audit.py --fetch
  python voynich_b1_mechanisms_paleography_audit.py --verify-fast
  python voynich_b1_mechanisms_paleography_audit.py
  python voynich_b1_mechanisms_paleography_audit.py --replot-from-json
"""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import time
import unicodedata
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial.distance import pdist, squareform
from scipy.stats import binomtest, fisher_exact, mannwhitneyu, spearmanr
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

RNG_SEED = 20261231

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
        "license": "Yale Beinecke Library MS 408 Public Domain IIIF v3",
    },
    "naibbe_tables.csv": {
        "url": "https://raw.githubusercontent.com/greshko/naibbe-cipher/main/references/naibbe_tables.csv",
        "license": "Michael A. Greshko (2025), Cryptologia, MIT License",
    },
    "naibbe_nathist.txt": {
        "url": "https://raw.githubusercontent.com/greshko/naibbe-cipher/main/encrypted/nathist_output_ciphertext.txt",
        "license": "Michael A. Greshko (2025), Cryptologia, MIT License",
    },
    "naibbe_nathist_respaced.txt": {
        "url": "https://raw.githubusercontent.com/greshko/naibbe-cipher/main/encrypted/nathist_output_ciphertext_respaced.txt",
        "license": "Michael A. Greshko (2025), Cryptologia, MIT License",
    },
    "timm_generated_text.txt": {
        "url": "https://raw.githubusercontent.com/TorstenTimm/SelfCitationTextgenerator/master/executable/generate/generated_text.txt",
        "license": "Torsten Timm & Andreas Schinner (2020), Cryptologia, MIT License",
    },
    "timm_conf.properties": {
        "url": "https://raw.githubusercontent.com/TorstenTimm/SelfCitationTextgenerator/master/executable/conf.properties",
        "license": "Torsten Timm & Andreas Schinner (2020), Cryptologia, MIT License",
    },
    "italian_dante_pg1012.txt": {
        "url": "https://www.gutenberg.org/cache/epub/1012/pg1012.txt",
        "license": "Project Gutenberg Public Domain (Dante, 14c Tuscan Italian)",
    },
    "latin_caesar_pg218.txt": {
        "url": "https://www.gutenberg.org/cache/epub/218/pg218.txt",
        "license": "Project Gutenberg Public Domain (Caesar)",
    },
    "latin_apicius_pg16439.txt": {
        "url": "https://www.gutenberg.org/cache/epub/16439/pg16439.txt",
        "license": "Project Gutenberg Public Domain (Apicius)",
    },
}

NAIBBE_TABLES = ["alpha", "beta1", "beta2", "beta3", "gamma1", "gamma2"]
NAIBBE_W52 = np.array([20, 8, 8, 8, 4, 4], dtype=float)
NAIBBE_W52 /= NAIBBE_W52.sum()


# ---------------------------------------------------------------------------
# Data Fetching & SHA-256 Verification
# ---------------------------------------------------------------------------
def fetch_file(url, out_path, retries=4):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 500:
        b = open(out_path, "rb").read()
        return len(b), hashlib.sha256(b).hexdigest()
    for att in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                b = r.read()
            if len(b) > 0:
                with open(out_path, "wb") as f:
                    f.write(b)
                return len(b), hashlib.sha256(b).hexdigest()
        except Exception:
            if att == retries - 1:
                raise
            time.sleep(1.5 * (att + 1))


def fetch_all_sources(data_dir):
    os.makedirs(data_dir, exist_ok=True)
    os.makedirs(os.path.join(data_dir, "iiif_500"), exist_ok=True)
    os.makedirs(os.path.join(data_dir, "iiif_900"), exist_ok=True)

    manifest = {"texts": {}, "iiif_500": {}, "iiif_900": {}}
    total_text_bytes = 0
    for fn, info in TEXT_SOURCES.items():
        sz, sha = fetch_file(info["url"], os.path.join(data_dir, fn))
        total_text_bytes += sz
        manifest["texts"][fn] = {"url": info["url"], "bytes": sz, "sha256": sha, "license": info["license"]}

    meta, _ = parse_ivtff(os.path.join(data_dir, "ZL3b-n.txt"))
    man_yale = json.load(open(os.path.join(data_dir, "yale_ms408_manifest.json"), encoding="utf-8"))
    svc_map = {}
    for it in man_yale.get("items", []):
        lbl = it.get("label", {}).get("none", [""])[0].strip()
        fid = "f" + lbl.lower().replace(" ", "")
        body = it["items"][0]["items"][0]["body"]
        s = body.get("service", [{}])[0].get("@id") or body.get("service", [{}])[0].get("id")
        if s and (fid in meta or fid in ("f67r", "f67v", "f68r", "f68v")):
            svc_map[fid] = s.rstrip("/")

    hi_fids = sorted(
        f for f in svc_map
        if (f in meta and meta[f].get("Q") in ("M", "T"))
        or f in ("f67r", "f67v", "f68r", "f68v", "f69r", "f71r", "f73r", "f73v")
    )
    all_fids = sorted(svc_map.keys())
    tasks = [(f, 500, os.path.join(data_dir, "iiif_500")) for f in all_fids] + [
        (f, 900, os.path.join(data_dir, "iiif_900")) for f in hi_fids
    ]

    def dl_img(fid, w, folder):
        url = f"{svc_map[fid]}/full/{w},/0/default.jpg"
        sz, sha = fetch_file(url, os.path.join(folder, f"{fid}.jpg"))
        return fid, w, sz, sha

    tot_img_bytes = 0
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(dl_img, f, w, d) for f, w, d in tasks]
        for fut in as_completed(futs):
            fid, w, sz, sha = fut.result()
            tot_img_bytes += sz
            manifest[f"iiif_{w}"][fid] = {"bytes": sz, "sha256": sha}

    # Compact manifest digest for images
    for k in ("iiif_500", "iiif_900"):
        items_str = "\n".join(f"{f}:{manifest[k][f]['sha256']}" for f in sorted(manifest[k]))
        manifest[f"{k}_summary"] = {
            "count": len(manifest[k]),
            "bytes": sum(v["bytes"] for v in manifest[k].values()),
            "digest_sha256": hashlib.sha256(items_str.encode()).hexdigest(),
        }
    manifest["total_bytes"] = total_text_bytes + tot_img_bytes
    return manifest


# ---------------------------------------------------------------------------
# Parsers & Text Utilities
# ---------------------------------------------------------------------------
def clean_eva_token(tok):
    tok = re.sub(r"<[^>]*>", "", tok)
    tok = re.sub(r"\[([^:\]]+):[^\]]+\]", r"\1", tok)
    tok = re.sub(r"\{[^}]*\}", "", tok)
    return re.sub(r"[^a-z]", "", tok.lower())


def parse_ivtff(path):
    meta = {}
    lines = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for raw in f:
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            mf = re.match(r"^<(f\d+[rv]\d*)>\s*(.*)", s)
            if mf:
                meta[mf.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", mf.group(2)))
                continue
            ml = re.match(r"^<(f\d+[rv]\d*)\.(\d+),([^>]+)>\s+(.*)$", s)
            if not ml:
                continue
            fid, lno, loc, body = ml.group(1), int(ml.group(2)), ml.group(3), ml.group(4)
            is_para = len(loc) >= 2 and loc[1] == "P"
            is_pstart = is_para and ((loc[0] in ("@", "*")) or ("<%>" in body))
            is_pend = is_para and ((loc[0] == "=") or ("<$>" in body))
            body_c = re.sub(r"![^!]*!", "", re.sub(r"<[^>]*>", " ", body))
            toks = [t for t in (clean_eva_token(x) for x in re.split(r"[.,\s]+", body_c)) if t]
            if not toks:
                continue
            m = meta.get(fid, {})
            lines.append({
                "folio": fid, "lno": lno,
                "quire": m.get("Q", "?"), "bifolio": m.get("B", "?"),
                "lang": m.get("L", "?"), "hand": m.get("H", "?"),
                "section": m.get("I", "?"),
                "is_para": is_para, "is_pstart": is_pstart, "is_pend": is_pend,
                "tokens": toks,
            })
    return meta, lines


def load_pg_plaintext(path):
    txt = open(path, encoding="utf-8", errors="replace").read()
    m1 = re.search(r"\*\*\* START OF.*?\*\*\*", txt)
    m2 = re.search(r"\*\*\* END OF.*?\*\*\*", txt)
    if m1:
        txt = txt[m1.end():]
    if m2:
        txt = txt[:m2.start()]
    lns = txt.splitlines()
    if len(lns) > 800:
        txt = "\n".join(lns[200:-300])
    return txt


def clean_plaintext_words(txt):
    nfd = unicodedata.normalize("NFD", txt)
    no_dia = "".join(c for c in nfd if unicodedata.category(c) != "Mn")
    no_dia = no_dia.replace("æ", "ae").replace("Æ", "ae").replace("œ", "oe").replace("Œ", "oe")
    words = re.findall(r"[A-Za-z]+", no_dia.lower())
    return [w.replace("w", "uu").replace("j", "i").replace("k", "c") for w in words if len(w) >= 1]


def pack_tokens_to_template(tokens, template_lines):
    n = len(tokens)
    packed = []
    idx = 0
    for rec in template_lines:
        k = len(rec["tokens"])
        chunk = [tokens[(idx + j) % n] for j in range(k)]
        idx += k
        r2 = dict(rec)
        r2["tokens"] = chunk
        packed.append(r2)
    return packed


def leaf_num(fid):
    m = re.match(r"f(\d+)([rv])", fid)
    return (int(m.group(1)), m.group(2)) if m else (-1, "?")


# ---------------------------------------------------------------------------
# Historical Generators & Ciphers (Exp 1)
# ---------------------------------------------------------------------------
def load_naibbe_tables(csv_path):
    glyph_map = {}
    with open(csv_path, encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            glyph_map[row["code"].strip()] = row["glyphs"].strip()
    unigram_glyphs = {g for c, g in glyph_map.items() if c.startswith("unigram_")}
    return glyph_map, unigram_glyphs


def naibbe_encrypt_stream(letters_str, glyph_map, unigram_glyphs, n_needed, rng, respacing=17):
    counts = [20, 8, 8, 8, 4, 4]
    def make_deck():
        d = [t for t, c in zip(NAIBBE_TABLES, counts) for _ in range(c)]
        rng.shuffle(d)
        return d
    deck = make_deck(); di = 0
    def draw():
        nonlocal deck, di
        if di >= len(deck):
            deck = make_deck(); di = 0
        v = deck[di]; di += 1
        return v
    L = len(letters_str); pos = 0; out = []; p_uni = respacing / 36.0
    while len(out) < n_needed:
        if pos >= L - 1: pos = 0
        if rng.random() < p_uni:
            ch = letters_str[pos]; pos += 1
            out.append(glyph_map.get(f"unigram_{draw()}_{ch}", "ol"))
        else:
            c1, c2 = letters_str[pos], letters_str[pos + 1]; pos += 2
            g = "chedy"
            for _ in range(30):
                g = glyph_map.get(f"prefix_{draw()}_{c1}", "ch") + glyph_map.get(f"suffix_{draw()}_{c2}", "y")
                if g not in unigram_glyphs:
                    break
            out.append(g)
    return out[:n_needed]


def build_naibbe_bifolio_corpus(letters_str, template_lines, glyph_map, unigram_glyphs, rng, sigma_bif=1.1, sigma_fol=0.45, line_pos_bias=False):
    bif_w, fol_w = {}, {}
    L = len(letters_str); pos = 0; out_lines = []; p_uni = 17.0 / 36.0
    base_log = np.log(NAIBBE_W52)
    for rec in template_lines:
        bk = (rec["quire"], rec["bifolio"]); fk = rec["folio"]
        if bk not in bif_w:
            bif_w[bk] = base_log + rng.normal(0.0, sigma_bif, size=6)
        if fk not in fol_w:
            w = np.exp(bif_w[bk] + rng.normal(0.0, sigma_fol, size=6))
            fol_w[fk] = w / w.sum()
        tw = fol_w[fk]
        k = len(rec["tokens"]); toks = []
        for idx in range(k):
            if pos >= L - 1: pos = 0
            cur_tw = tw.copy()
            if line_pos_bias:
                if idx == 0:
                    cur_tw = cur_tw * np.array([0.3, 0.5, 0.8, 0.8, 3.0, 3.0]); cur_tw /= cur_tw.sum()
                elif idx == k - 1:
                    cur_tw = cur_tw * np.array([0.5, 2.0, 1.5, 2.0, 0.6, 0.6]); cur_tw /= cur_tw.sum()
            if rng.random() < p_uni:
                ch = letters_str[pos]; pos += 1
                t = NAIBBE_TABLES[rng.choice(6, p=cur_tw)]
                g = glyph_map.get(f"unigram_{t}_{ch}", "ol")
            else:
                c1, c2 = letters_str[pos], letters_str[pos + 1]; pos += 2
                g = "chedy"
                for _ in range(25):
                    t1 = NAIBBE_TABLES[rng.choice(6, p=cur_tw)]
                    t2 = NAIBBE_TABLES[rng.choice(6, p=cur_tw)]
                    g = glyph_map.get(f"prefix_{t1}_{c1}", "ch") + glyph_map.get(f"suffix_{t2}_{c2}", "y")
                    if g not in unigram_glyphs:
                        break
            if line_pos_bias and idx == k - 1 and not rec["is_pend"] and rng.random() < 0.16:
                g = (g[:-1] + "m") if len(g) > 1 else (g + "m")
            elif line_pos_bias and idx == 0 and rec["is_pstart"] and rng.random() < 0.45:
                g = rng.choice(["p", "f"]) + g
            toks.append(g)
        r2 = dict(rec); r2["tokens"] = toks; out_lines.append(r2)
    return out_lines


def build_bifolio_syllabic_cipher(plain_words, template_lines, rng, sigma_bif=1.1, sigma_fol=0.45):
    """Word-preserving bifolio-keyed verbose/syllabic homophonic cipher (answers f18d open Q#2)."""
    short_atoms = ["a","o","e","y","ch","sh","qo","d","k","t","l","r","s","n","i","in","ol","or","al","ar","dy","ey","ai"]
    letters = "abcdefghilmnopqrstuvxyz"
    atom_pool = {ch: [short_atoms[(idx * 3 + ti * 5) % len(short_atoms)] for ti in range(6)] for idx, ch in enumerate(letters)}
    bif_w, fol_w = {}, {}; out_lines = []; widx = 0; n_pw = len(plain_words)
    for rec in template_lines:
        bk = (rec["quire"], rec["bifolio"]); fk = rec["folio"]
        if bk not in bif_w: bif_w[bk] = rng.normal(0.0, sigma_bif, size=6)
        if fk not in fol_w:
            w = np.exp(bif_w[bk] + rng.normal(0.0, sigma_fol, size=6))
            fol_w[fk] = w / w.sum()
        tw = fol_w[fk]; toks = []
        for _ in range(len(rec["tokens"])):
            pw = plain_words[widx % n_pw]; widx += 1
            toks.append("".join(atom_pool.get(ch, atom_pool["a"])[rng.choice(6, p=tw)] for ch in pw[:5]))
        r2 = dict(rec); r2["tokens"] = toks; out_lines.append(r2)
    return out_lines


def build_cappelli_bifolio_latin(plain_words, template_lines, rng):
    """Medieval Cappelli Latin abbreviation engine + bifolio-level orthographic variant preference."""
    rules = [
        ("bus$", ["9", "b"]), ("que$", ["q", "q3"]), ("tur$", ["t", "tr"]),
        ("rum$", ["r", "rm"]), ("us$", ["9", "s"]), ("um$", ["m", "u"]),
        ("^per", ["p", "pr"]), ("^pro", ["p", "po"]), ("^con", ["c", "cn"]),
        ("en", ["e", "n"]), ("in", ["i", "in"]), ("an", ["a", "an"]),
    ]
    # Map abbreviation markers to clean lowercase letters for unified alphabet evaluation
    clean_map = {"9": "x", "3": "z"}
    bif_pref = {}; out_lines = []; widx = 0; n_pw = len(plain_words)
    for rec in template_lines:
        bk = (rec["quire"], rec["bifolio"])
        if bk not in bif_pref:
            # Each physical bifolio chooses a scribal abbreviation habit probability vector
            bif_pref[bk] = rng.uniform(0.15, 0.90, size=len(rules))
        probs = bif_pref[bk]; toks = []
        for _ in range(len(rec["tokens"])):
            w = plain_words[widx % n_pw]; widx += 1
            for ri, (pat, reps) in enumerate(rules):
                if rng.random() < probs[ri]:
                    rep = reps[0] if probs[ri] > 0.5 else reps[1]
                    w = re.sub(pat, rep, w)
            w = "".join(clean_map.get(c, c) for c in w if c.isalpha() or c in clean_map)
            toks.append(w or "a")
        r2 = dict(rec); r2["tokens"] = toks; out_lines.append(r2)
    return out_lines


def build_rugg_2d_bifolio_grille(template_lines, zl3b_lines, rng, sigma_bif=0.85, sigma_fol=0.35, line_aware=True, slide_p=0.08):
    pref_c, mid_c, suf_c = Counter(), Counter(), Counter()
    for rec in zl3b_lines:
        for w in rec["tokens"]:
            if len(w) <= 2: pref_c[w] += 1
            elif len(w) <= 4: pref_c[w[:2]] += 1; suf_c[w[2:]] += 1
            else: pref_c[w[:2]] += 1; mid_c[w[2:-2]] += 1; suf_c[w[-2:]] += 1
    prefs = [k for k, _ in pref_c.most_common(36)]
    mids = [""] * 6 + [k for k, _ in mid_c.most_common(30)]
    sufs = [k for k, _ in suf_c.most_common(36)]
    p_base = np.array([pref_c[k] for k in prefs], dtype=float); p_base /= p_base.sum()
    m_base = np.array([0.06] * 6 + [mid_c[k] for k in mids[6:]], dtype=float); m_base /= m_base.sum()
    s_base = np.array([suf_c[k] for k in sufs], dtype=float); s_base /= s_base.sum()
    init_prefs = [k for k in prefs if k[0] in "pftk"] or prefs[:8]
    fin_sufs = [k for k in sufs if k[-1] in "mg"] or ["am", "om", "ym", "im"]

    bif_p, bif_m, bif_s, fol_p, fol_m, fol_s = {}, {}, {}, {}, {}, {}
    out_lines = []
    for rec in template_lines:
        bk = (rec["quire"], rec["bifolio"]); fk = rec["folio"]
        if bk not in bif_p:
            bif_p[bk] = np.log(p_base + 1e-6) + rng.normal(0.0, sigma_bif, len(prefs))
            bif_m[bk] = np.log(m_base + 1e-6) + rng.normal(0.0, sigma_bif * 0.7, len(mids))
            bif_s[bk] = np.log(s_base + 1e-6) + rng.normal(0.0, sigma_bif, len(sufs))
        if fk not in fol_p:
            wp = np.exp(bif_p[bk] + rng.normal(0.0, sigma_fol, len(prefs))); fol_p[fk] = wp / wp.sum()
            wm = np.exp(bif_m[bk] + rng.normal(0.0, sigma_fol * 0.7, len(mids))); fol_m[fk] = wm / wm.sum()
            ws = np.exp(bif_s[bk] + rng.normal(0.0, sigma_fol, len(sufs))); fol_s[fk] = ws / ws.sum()
        wp, wm, ws = fol_p[fk], fol_m[fk], fol_s[fk]
        k = len(rec["tokens"]); toks = []; prev_pi = prev_si = None
        for idx in range(k):
            pi = prev_pi if (prev_pi is not None and rng.random() < slide_p) else rng.choice(len(prefs), p=wp)
            mi = rng.choice(len(mids), p=wm)
            si = prev_si if (prev_si is not None and rng.random() < slide_p) else rng.choice(len(sufs), p=ws)
            prev_pi, prev_si = pi, si
            ps, ms, ss = prefs[pi], mids[mi], sufs[si]
            if line_aware:
                if idx == 0 and rec["is_pstart"] and rng.random() < 0.50:
                    ps = rng.choice(["po", "pc", "fo", "fc", "pa", "fa"])
                elif idx == 0 and rng.random() < 0.18:
                    ps = rng.choice(init_prefs)
                if idx == k - 1 and not rec["is_pend"] and rng.random() < 0.17:
                    ss = rng.choice(fin_sufs)
            toks.append(ps + ms + ss)
        r2 = dict(rec); r2["tokens"] = toks; out_lines.append(r2)
    return out_lines


def build_timm_bifolio_selfcitation(template_lines, zl3b_lines, rng, p_copy=0.04, p_mut=0.78, line_aware=True):
    wc = Counter(w for r in zl3b_lines for w in r["tokens"])
    seed_pool = [w for w, _ in wc.most_common(120)]
    sim_groups = [["o","a","y"], ["d","l","s"], ["n","r","l","m"], ["r","s"], ["k","t","p","f"], ["o","e"], ["c","e"]]
    sim_map = defaultdict(list)
    for grp in sim_groups:
        for ch in grp:
            for ch2 in grp:
                if ch2 != ch: sim_map[ch].append(ch2)
    legal_bg = {("^" + w + "$")[i:i+2] for r in zl3b_lines for w in r["tokens"] for i in range(len(w) + 1)}

    def mutate_timm(w):
        if len(w) <= 1: return rng.choice(seed_pool)
        for _ in range(12):
            op = rng.choice(["sub", "sub", "ins", "del"])
            if op == "sub":
                pos = rng.integers(0, len(w))
                cands = sim_map.get(w[pos], ["o","e","a","y","d","l","r","k","t"])
                w2 = w[:pos] + cands[rng.integers(0, len(cands))] + w[pos+1:]
            elif op == "ins" and len(w) < 9:
                pos = rng.integers(0, len(w) + 1)
                w2 = w[:pos] + rng.choice(["o","e","a","y","i","h","k","t","d","l","r"]) + w[pos:]
            elif op == "del" and len(w) > 2:
                pos = rng.integers(0, len(w))
                w2 = w[:pos] + w[pos+1:]
            else:
                continue
            ww = "^" + w2 + "$"
            if all(ww[i:i+2] in legal_bg for i in range(len(ww) - 1)):
                return w2
        return w

    bif_bufs = defaultdict(lambda: list(rng.choice(seed_pool, size=25, replace=False)))
    out_lines = []
    for rec in template_lines:
        buf = bif_bufs[(rec["quire"], rec["bifolio"])]
        k = len(rec["tokens"]); toks = []
        for idx in range(k):
            win = buf[-80:]
            src = win[rng.integers(0, len(win))]
            u = rng.random()
            if u < p_copy: w = src
            elif u < p_copy + p_mut: w = mutate_timm(src)
            else: w = seed_pool[rng.integers(0, len(seed_pool))]
            if toks and w == toks[-1] and rng.random() < 0.7:
                w = mutate_timm(w)
            if line_aware:
                if idx == 0 and rec["is_pstart"] and rng.random() < 0.45 and w[0] not in "pf":
                    w = rng.choice(["p", "f"]) + w
                elif idx == k - 1 and not rec["is_pend"] and rng.random() < 0.16 and w[-1] != "m":
                    w = (w[:-1] + "m") if len(w) > 2 else (w + "m")
            toks.append(w); buf.append(w)
        r2 = dict(rec); r2["tokens"] = toks; out_lines.append(r2)
    return out_lines


# ---------------------------------------------------------------------------
# Exact Kraft=1 Language Models & Multi-Axis Evaluator (Exp 1)
# ---------------------------------------------------------------------------
def build_wb_char_ngram(tokens, n):
    ctx_counts = [defaultdict(Counter) for _ in range(n)]
    ctx_totals = [Counter() for _ in range(n)]
    vocab = set(["$"])
    for w in tokens:
        s = "^" * (n - 1) + w + "$"
        for ch in w: vocab.add(ch)
        for i in range(n - 1, len(s)):
            ch = s[i]
            for order in range(1, n + 1):
                ctx = s[i - order + 1:i] if order > 1 else ""
                ctx_counts[order - 1][ctx][ch] += 1
                ctx_totals[order - 1][ctx] += 1
    V = len(vocab) + 1
    cache = {}
    def prob(ctx, ch, order):
        key = (ctx, ch, order)
        v = cache.get(key)
        if v is not None: return v
        if order == 0:
            res = 1.0 / V
        else:
            cm = ctx_counts[order - 1].get(ctx)
            if not cm:
                res = prob(ctx[1:] if ctx else "", ch, order - 1)
            else:
                tot = ctx_totals[order - 1][ctx]
                T = len(cm)
                lam = tot / (tot + T)
                res = lam * (cm.get(ch, 0) / tot) + (1.0 - lam) * prob(ctx[1:] if ctx else "", ch, order - 1)
        cache[key] = res
        return res
    return prob, vocab


def eval_wb_bpt(tokens, prob_fn, n):
    bits = 0.0
    for w, cnt in Counter(tokens).items():
        s = "^" * (n - 1) + w + "$"
        wb = 0.0
        for i in range(n - 1, len(s)):
            wb -= math.log2(max(prob_fn(s[i - n + 1:i] if n > 1 else "", s[i], n), 1e-15))
        bits += wb * cnt
    return bits / max(len(tokens), 1)


def fit_eval_slot_pss_em(train_toks, test_toks):
    """Exact Kraft=1 EM Prefix-Stem-Suffix independent model (trained strictly on train quires)."""
    pc, sc = Counter({"": len(train_toks)}), Counter({"": len(train_toks)})
    for w in train_toks:
        if len(w) >= 2: pc[w[:1]] += 1; sc[w[-1:]] += 1
        if len(w) >= 3: pc[w[:2]] += 1; sc[w[-2:]] += 1
        if len(w) >= 4: sc[w[-3:]] += 1
    prefs = set([""] + [k for k, _ in pc.most_common(25)])
    sufs = set([""] + [k for k, _ in sc.most_common(25)])

    tc_tr = Counter(train_toks)
    word_splits = {}
    for w in tc_tr:
        sp = []; L = len(w)
        for lp in (0, 1, 2):
            if lp >= L: continue
            p = w[:lp]
            if p not in prefs: continue
            for ls in (0, 1, 2, 3):
                if lp + ls >= L: continue
                s = w[L - ls:] if ls > 0 else ""
                if s not in sufs: continue
                sp.append((p, w[lp:L - ls], s))
        word_splits[w] = sp

    p_cnt, m_cnt, s_cnt = Counter(), Counter(), Counter()
    for w, cnt in tc_tr.items():
        sp = word_splits[w]; u = cnt / len(sp)
        for p, m, s in sp:
            p_cnt[p] += u; m_cnt[m] += u; s_cnt[s] += u
    N = float(len(train_toks))
    for _ in range(4):
        np_c, nm_c, ns_c = Counter(), Counter(), Counter()
        for w, cnt in tc_tr.items():
            sp = word_splits[w]
            ws = [(p_cnt[p] / N) * (m_cnt[m] / N) * (s_cnt[s] / N) for p, m, s in sp]
            tot = sum(ws) or 1e-30
            for (p, m, s), wt in zip(sp, ws):
                f = cnt * (wt / tot)
                np_c[p] += f; nm_c[m] += f; ns_c[s] += f
        p_cnt, m_cnt, s_cnt = np_c, nm_c, ns_c

    stems_for_c2 = [m for m, c in m_cnt.items() if c >= 0.5 for _ in range(max(1, int(round(c))))]
    stem_c2, _ = build_wb_char_ngram(stems_for_c2, 2)
    norm_ne = max(1.0 - stem_c2("^", "$", 2), 1e-9)

    Vp, Vs = len(prefs), len(sufs)
    T_m = sum(1 for c in m_cnt.values() if c > 0.01)
    lam_m = N / (N + T_m)
    pp_map = {p: (p_cnt[p] + 0.5) / (N + 0.5 * Vp) for p in prefs}
    ps_map = {s: (s_cnt[s] + 0.5) / (N + 0.5 * Vs) for s in sufs}

    bits = 0.0
    for w, cnt in Counter(test_toks).items():
        L = len(w); p_word = 0.0
        for lp in (0, 1, 2):
            if lp >= L: continue
            p = w[:lp]
            if p not in prefs: continue
            pp = pp_map[p]
            for ls in (0, 1, 2, 3):
                if lp + ls >= L: continue
                s = w[L - ls:] if ls > 0 else ""
                if s not in sufs: continue
                m = w[lp:L - ls]
                pm_uni = m_cnt[m] / N if m in m_cnt else 0.0
                ms = "^" + m + "$"
                pm_c2 = 1.0
                for i in range(1, len(ms)):
                    pm_c2 *= stem_c2(ms[i - 1:i], ms[i], 2)
                pm_c2 /= norm_ne
                p_word += pp * (lam_m * pm_uni + (1.0 - lam_m) * pm_c2) * ps_map[s]
        bits -= cnt * math.log2(max(p_word, 1e-30))
    return bits / max(len(test_toks), 1)


def edit_dist_1(a, b):
    la, lb = len(a), len(b)
    if abs(la - lb) > 1 or a == b: return False
    if la == lb: return sum(x != y for x, y in zip(a, b)) == 1
    if la > lb: a, b, la, lb = b, a, lb, la
    i = j = diff = 0
    while i < la and j < lb:
        if a[i] == b[j]: i += 1; j += 1
        else:
            diff += 1
            if diff > 1: return False
            j += 1
    return True


def jsd(c1, c2):
    keys = set(c1) | set(c2)
    t1, t2 = sum(c1.values()), sum(c2.values())
    if t1 == 0 or t2 == 0: return 0.0
    val = 0.0
    for k in keys:
        p, q = c1[k] / t1, c2[k] / t2
        m = 0.5 * (p + q)
        if p > 0: val += 0.5 * p * math.log2(p / m)
        if q > 0: val += 0.5 * q * math.log2(q / m)
    return val


def compute_char_h2(tokens):
    bg, ug = Counter(), Counter()
    for w in tokens:
        s = "^" + w + "$"
        for i in range(len(s) - 1):
            ug[s[i]] += 1; bg[(s[i], s[i + 1])] += 1
    tot = sum(bg.values()) or 1
    return -sum((c / tot) * math.log2(c / ug[a]) for (a, b), c in bg.items())


def evaluate_corpus(name, lines, group_key="quire", eval_stars_macro=True, rng_seed=42):
    rng = np.random.default_rng(rng_seed)
    by_g = defaultdict(list)
    for r in lines:
        if r[group_key] != "?":
            by_g[r[group_key]].append(r)
    groups = sorted(by_g.keys())
    all_toks = [t for r in lines for t in r["tokens"]]
    h2 = compute_char_h2(all_toks)

    bpt3, bpt4, bpt5, bpt_slot = [], [], [], []
    dh_word_gains = []
    sub_w_list, wc_s_list = [], []
    max_kraft_err = 0.0

    for gh in groups:
        tr_lines = [r for g in groups if g != gh for r in by_g[g]]
        te_lines = by_g[gh]
        tr_toks = [t for r in tr_lines for t in r["tokens"]]
        te_toks = [t for r in te_lines for t in r["tokens"]]
        if len(te_toks) < 50: continue

        p5, v3 = build_wb_char_ngram(tr_toks, 5)
        bpt3.append(eval_wb_bpt(te_toks, p5, 3))
        bpt4.append(eval_wb_bpt(te_toks, p5, 4))
        bpt5.append(eval_wb_bpt(te_toks, p5, 5))
        p3 = p5
        bpt_slot.append(fit_eval_slot_pss_em(tr_toks, te_toks))

        # Nested LOQO word-bigram gain
        tr_gs = [g for g in groups if g != gh]
        half = max(1, len(tr_gs) // 2)
        in_tr = [t for g in tr_gs[:half] for r in by_g[g] for t in r["tokens"]]
        in_va = [r["tokens"] for g in tr_gs[half:] for r in by_g[g]]
        uc_in = Counter(in_tr); N_in = len(in_tr); V_in = len(uc_in) + 1
        bc_in = defaultdict(Counter); bt_in = Counter()
        for g in tr_gs[:half]:
            for r in by_g[g]:
                ts = r["tokens"]
                for i in range(len(ts) - 1):
                    bc_in[ts[i]][ts[i + 1]] += 1; bt_in[ts[i]] += 1
        best_a, best_loss = 0.0, 1e18
        for a in (0.0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7):
            loss = 0.0
            for ts in in_va:
                for i in range(1, len(ts)):
                    pu = (uc_in[ts[i]] + 0.5) / (N_in + 0.5 * V_in)
                    bt = bt_in[ts[i - 1]]
                    pb = (bc_in[ts[i - 1]][ts[i]] / bt) if bt > 0 else pu
                    loss -= math.log2(max((1.0 - a) * pu + a * pb, 1e-15))
            if loss < best_loss: best_loss, best_a = loss, a
        uc_tr = Counter(tr_toks); N_tr = len(tr_toks); V_tr = len(uc_tr) + 1
        bc_tr = defaultdict(Counter); bt_tr = Counter()
        for r in tr_lines:
            ts = r["tokens"]
            for i in range(len(ts) - 1):
                bc_tr[ts[i]][ts[i + 1]] += 1; bt_tr[ts[i]] += 1
        l_uni = l_mix = 0.0; npairs = 0
        for r in te_lines:
            ts = r["tokens"]
            for i in range(1, len(ts)):
                pu = (uc_tr[ts[i]] + 0.5) / (N_tr + 0.5 * V_tr)
                bt = bt_tr[ts[i - 1]]
                pb = (bc_tr[ts[i - 1]][ts[i]] / bt) if bt > 0 else pu
                l_uni -= math.log2(max(pu, 1e-15))
                l_mix -= math.log2(max((1.0 - best_a) * pu + best_a * pb, 1e-15))
                npairs += 1
        if npairs > 0: dh_word_gains.append((l_uni - l_mix) / npairs)

        # Exact Witten-Bell Kraft=1 causal online folio adaptation
        vlist = sorted(v3)
        te_fol = defaultdict(list)
        for r in te_lines: te_fol[r["folio"]].extend(r["tokens"])
        bb = bsub = bwc = bboth = 0.0; nev = 0; chk = False
        for fid, ftoks in te_fol.items():
            c2c = defaultdict(Counter); c2t = Counter(); wc = Counter(); wt = 0
            for w in ftoks:
                s3 = "^^" + w + "$"
                pwb = pws = 1.0
                for i in range(2, len(s3)):
                    ch = s3[i]; ctx = s3[i - 2:i]; prev = s3[i - 1]
                    pb = p3(ctx, ch, 3)
                    pwb *= pb
                    tc = c2t[prev]
                    if tc > 0:
                        Tl = len(c2c[prev])
                        lam_wb = tc / (tc + Tl)
                        ploc = lam_wb * (c2c[prev][ch] / tc) + (1.0 - lam_wb) * pb
                        a_s = 0.30 * (tc / (tc + 20.0))
                        pmix = (1.0 - a_s) * pb + a_s * ploc
                        if not chk and tc > 8:
                            spb = sum(p3(ctx, c, 3) for c in vlist) + p3(ctx, "\x01", 3)
                            spl = sum(lam_wb * (c2c[prev][c] / tc) + (1.0 - lam_wb) * p3(ctx, c, 3) for c in vlist) + (1.0 - lam_wb) * p3(ctx, "\x01", 3)
                            max_kraft_err = max(max_kraft_err, abs((1.0 - a_s) * spb + a_s * spl - 1.0))
                            chk = True
                    else:
                        pmix = pb
                    pws *= pmix
                aw = 0.12 * (wt / (wt + 40.0)) if wt > 0 else 0.0
                pwc = (wc[w] / wt) if wt > 0 else 0.0
                bb -= math.log2(max(pwb, 1e-30))
                bsub -= math.log2(max(pws, 1e-30))
                bwc -= math.log2(max((1.0 - aw) * pwb + aw * pwc, 1e-30))
                bboth -= math.log2(max((1.0 - aw) * pws + aw * pwc, 1e-30))
                nev += 1
                wc[w] += 1; wt += 1
                s2 = "^" + w + "$"
                for i in range(1, len(s2)):
                    c2c[s2[i - 1]][s2[i]] += 1; c2t[s2[i - 1]] += 1
        sub_w_list.append((bwc - bboth) / nev)
        wc_s_list.append((bsub - bboth) / nev)

    n_g = len(bpt3)
    c3_lt_slot = sum(a < b for a, b in zip(bpt3, bpt_slot))
    c5_lt_c4 = sum(a < b for a, b in zip(bpt5, bpt4))
    d34 = float(np.mean(bpt4) - np.mean(bpt3))

    # Line boundary JSD & Interior-only EX/ED1 permutation z
    ini_c, mid_c, fin_c, mid_e = Counter(), Counter(), Counter(), Counter()
    in_pairs, xl_pairs, int_lines = [], [], []
    for idx, r in enumerate(lines):
        ts = r["tokens"]
        if len(ts) >= 3:
            ini_c[ts[0][0]] += 1; fin_c[ts[-1][-1]] += 1
            for t in ts[1:-1]: mid_c[t[0]] += 1; mid_e[t[-1]] += 1
            int_lines.append(ts[1:-1])
        for i in range(len(ts) - 1): in_pairs.append((ts[i], ts[i + 1]))
        if idx + 1 < len(lines) and lines[idx + 1]["folio"] == r["folio"] and not r["is_pend"] and not lines[idx + 1]["is_pstart"]:
            xl_pairs.append((ts[-1], lines[idx + 1]["tokens"][0]))
    jsd_init = jsd(ini_c, mid_c); jsd_fin = jsd(fin_c, mid_e)
    obs_ed1 = sum(edit_dist_1(a, b) for a, b in in_pairs) / max(len(in_pairs), 1)
    xl_ed1 = sum(edit_dist_1(a, b) for a, b in xl_pairs) / max(len(xl_pairs), 1)
    xl_ratio = obs_ed1 / max(xl_ed1, 1e-6)

    obs_int_ed1 = sum(edit_dist_1(ts[i], ts[i + 1]) for ts in int_lines for i in range(len(ts) - 1))
    obs_int_ex = sum(ts[i] == ts[i + 1] for ts in int_lines for i in range(len(ts) - 1))
    n_int_p = max(sum(max(0, len(ts) - 1) for ts in int_lines), 1)
    null_ed1, null_ex = [], []
    for _ in range(40):
        ce = cx = 0
        for ts in int_lines:
            if len(ts) < 2: continue
            pt = list(ts); rng.shuffle(pt)
            for i in range(len(pt) - 1):
                if pt[i] == pt[i + 1]: cx += 1
                elif edit_dist_1(pt[i], pt[i + 1]): ce += 1
        null_ed1.append(ce / n_int_p); null_ex.append(cx / n_int_p)
    int_ed1_z = (obs_int_ed1 / n_int_p - float(np.mean(null_ed1))) / max(float(np.std(null_ed1)), 1e-9)
    int_ex_z = (obs_int_ex / n_int_p - float(np.mean(null_ex))) / max(float(np.std(null_ex)), 1e-9)

    # Macro block evaluation (Stars_B Quire T or entire slice if matched-size)
    macro_lines = [r for r in lines if r["quire"] == "T" and r["section"] == "S"] if eval_stars_macro else lines
    by_fol = defaultdict(list); fmeta = {}
    for r in macro_lines:
        by_fol[r["folio"]].extend(r["tokens"])
        fmeta[r["folio"]] = (r["quire"], r["bifolio"])
    fids = sorted(f for f in by_fol if len(by_fol[f]) >= 20)
    if len(fids) >= 8:
        all_w = []; f_lens = [len(by_fol[f]) for f in fids]
        for f in fids: all_w.extend(by_fol[f])
        Nb = len(all_w)
        def calc_mi(seq):
            wc = Counter(seq); mi = 0.0; pos = 0
            for fl in f_lens:
                pf = fl / Nb; fc = Counter(seq[pos:pos + fl]); pos += fl
                for w, c in fc.items():
                    pwf = c / Nb
                    mi += pwf * math.log2(pwf / ((wc[w] / Nb) * pf))
            return mi
        mi_obs = calc_mi(all_w)
        tmp = list(all_w); nulls = []
        for _ in range(25):
            rng.shuffle(tmp); nulls.append(calc_mi(tmp))
        i_ex = mi_obs - float(np.mean(nulls))
        wtc = Counter(all_w); wmc = Counter()
        for f in fids:
            for w, c in Counter(by_fol[f]).items():
                if c > wmc[w]: wmc[w] = c
        elig = [w for w, c in wtc.items() if c >= 3]
        kw50 = sum(wmc[w] / wtc[w] >= 0.5 for w in elig) / max(len(elig), 1)
        num50 = den50 = 0
        for f in fids:
            ts = by_fol[f]
            for i in range(len(ts) - 50):
                num50 += (ts[i] == ts[i + 50]); den50 += 1
        r50 = (num50 / max(den50, 1)) / max(sum((c / Nb) ** 2 for c in wtc.values()), 1e-9)
        c2v = {}
        for f in fids:
            cc = Counter(("^" + w + "$")[i:i + 2] for w in by_fol[f] for i in range(len(w) + 1))
            nrm = math.sqrt(sum(v * v for v in cc.values())) or 1.0
            c2v[f] = {k: v / nrm for k, v in cc.items()}
        cj, fc = [], []
        for i in range(len(fids)):
            for j in range(i + 1, len(fids)):
                fa, fb = fids[i], fids[j]
                if fmeta[fa][0] != fmeta[fb][0]: continue
                na, sa = leaf_num(fa); nb, sb = leaf_num(fb)
                if na == nb: continue
                is_face = (sa == "v" and sb == "r" and nb == na + 1) or (sb == "v" and sa == "r" and na == nb + 1)
                is_conj = (fmeta[fa][1] == fmeta[fb][1] and fmeta[fa][1] != "?")
                sim = sum(v * c2v[fb].get(k, 0.0) for k, v in c2v[fa].items())
                if is_conj and not is_face: cj.append(sim)
                elif is_face and not is_conj: fc.append(sim)
        cf_c2 = (float(np.mean(cj)) - float(np.mean(fc))) if (cj and fc) else 0.0
    else:
        i_ex = kw50 = cf_c2 = 0.0; r50 = 1.0

    return {
        "name": name, "n_tok": len(all_toks), "n_types": len(set(all_toks)),
        "mean_len": round(float(np.mean([len(t) for t in all_toks])), 3),
        "H2": round(h2, 3),
        "c3_bpt": round(float(np.mean(bpt3)), 3), "c4_bpt": round(float(np.mean(bpt4)), 3),
        "c5_bpt": round(float(np.mean(bpt5)), 3), "slot_bpt": round(float(np.mean(bpt_slot)), 3),
        "c3_lt_slot": f"{c3_lt_slot}/{n_g}", "c3_lt_slot_frac": round(c3_lt_slot / max(n_g, 1), 3),
        "c5_lt_c4": f"{c5_lt_c4}/{n_g}", "c5_lt_c4_frac": round(c5_lt_c4 / max(n_g, 1), 3),
        "d34": round(d34, 4), "dH_word": round(float(np.mean(dh_word_gains)), 4),
        "jsd_init": round(jsd_init, 4), "jsd_fin": round(jsd_fin, 4),
        "int_ex_z": round(int_ex_z, 2), "int_ed1_z": round(int_ed1_z, 2),
        "xl_ed1_ratio": round(xl_ratio, 2),
        "sub_given_wc": round(float(np.mean(sub_w_list)), 4),
        "wc_given_sub": round(float(np.mean(wc_s_list)), 4),
        "sub_pos_g": f"{sum(x > 0 for x in sub_w_list)}/{n_g}",
        "stars_I_ex": round(i_ex, 4), "stars_kw50": round(kw50, 4),
        "stars_r50": round(r50, 2), "stars_CF_c2": round(cf_c2, 4),
        "kraft_err": float(f"{max_kraft_err:.2e}"),
    }


def add_pareto_distances(rows):
    """Compute standardized L2 Pareto error to Voynich_ZL3b_All across 10 orthogonal axes."""
    ref = next(r for r in rows if r["name"] == "Voynich_ZL3b_All")
    # Axes and reference scales (robust natural dispersion scales)
    axes = [
        ("H2", 0.30),
        ("d34", 0.25),
        ("c5_lt_c4_frac", 0.35),
        ("c3_lt_slot_frac", 0.35),
        ("dH_word", 0.15),
        ("jsd_init", 0.08),
        ("int_ed1_z", 3.0),
        ("sub_given_wc", 0.12),
        ("stars_I_ex", 0.08),
        ("stars_kw50", 0.10),
        ("stars_CF_c2", 0.02),
    ]
    for r in rows:
        diffs = [(r[k] - ref[k]) / sc for k, sc in axes]
        r["pareto_l2"] = round(float(math.sqrt(sum(d * d for d in diffs) / len(diffs))), 3)
        # Hard failure count across 8 canonical Voynich gates
        fails = []
        if not (1.80 <= r["H2"] <= 2.45): fails.append("H2")
        if r["c3_lt_slot_frac"] < 0.85: fails.append("c3<Slot")
        if r["c5_lt_c4_frac"] > 0.20 or r["d34"] < -0.15: fails.append("Order5/d34")
        if r["dH_word"] > 0.06: fails.append("dHw*")
        if r["jsd_init"] < 0.05 or r["jsd_fin"] < 0.03: fails.append("LineJSD")
        if r["int_ed1_z"] < 0.5 or r["int_ex_z"] > 3.5: fails.append("IntED1/EX")
        if r["sub_given_wc"] < 0.05 or r["sub_given_wc"] < r["wc_given_sub"]: fails.append("Sub>WC")
        if r["stars_I_ex"] < 0.08 or r["stars_kw50"] > 0.22 or r["stars_CF_c2"] < 0.008: fails.append("Macro/Bif")
        r["n_gates_pass"] = 8 - len(fails)
        r["failed_gates"] = ",".join(fails) if fails else "NONE"
    return rows


def run_exp1(data_dir):
    print("\n================ EXP 1: HISTORICAL GENERATIVE MECHANISMS PARETO AUDIT ================")
    _, zl_lines = parse_ivtff(os.path.join(data_dir, "ZL3b-n.txt"))
    _, it_lines = parse_ivtff(os.path.join(data_dir, "IT2a-n.txt"))
    zl_para = [r for r in zl_lines if r["is_para"] and r["quire"] != "?"]
    it_para = [r for r in it_lines if r["is_para"] and r["quire"] != "?"]
    zl_cb = [r for r in zl_para if r["lang"] == "B"]
    zl_ca = [r for r in zl_para if r["lang"] == "A"]

    glyph_map, unigram_glyphs = load_naibbe_tables(os.path.join(data_dir, "naibbe_tables.csv"))
    dante_words = clean_plaintext_words(load_pg_plaintext(os.path.join(data_dir, "italian_dante_pg1012.txt")))
    latin_words = (
        clean_plaintext_words(load_pg_plaintext(os.path.join(data_dir, "latin_caesar_pg218.txt")))
        + clean_plaintext_words(load_pg_plaintext(os.path.join(data_dir, "latin_apicius_pg16439.txt")))
    )
    dante_letters = "".join(dante_words)
    latin_letters = "".join(latin_words)

    pliny_raw = [t for t in (clean_eva_token(x) for x in open(os.path.join(data_dir, "naibbe_nathist.txt"), encoding="utf-8").read().split()) if t]
    pliny_res = [t for t in (clean_eva_token(x) for x in open(os.path.join(data_dir, "naibbe_nathist_respaced.txt"), encoding="utf-8").read().split()) if t]
    timm_pub_toks = [
        t for l in open(os.path.join(data_dir, "timm_generated_text.txt"), encoding="utf-8")
        if l.strip() and not l.startswith("#")
        for t in (clean_eva_token(x) for x in l.split()) if t
    ]

    n_need = sum(len(r["tokens"]) for r in zl_para)
    rng = np.random.default_rng(RNG_SEED)

    corpora = [
        ("Voynich_ZL3b_All", zl_para),
        ("Voynich_IT2a_All", it_para),
        ("Voynich_CurrierB", zl_cb),
        ("Voynich_CurrierA", zl_ca),
        ("Naibbe_Pliny_Pub", pack_tokens_to_template(pliny_raw, zl_para)),
        ("Naibbe_Pliny_Respaced", pack_tokens_to_template(pliny_res, zl_para)),
        ("Naibbe_Dante_Static52", pack_tokens_to_template(naibbe_encrypt_stream(dante_letters, glyph_map, unigram_glyphs, n_need, rng), zl_para)),
        ("Naibbe_Dante_BifolioKey", build_naibbe_bifolio_corpus(dante_letters, zl_para, glyph_map, unigram_glyphs, rng, 1.1, 0.45, False)),
        ("Naibbe_Dante_Bif_LinePos", build_naibbe_bifolio_corpus(dante_letters, zl_para, glyph_map, unigram_glyphs, rng, 1.1, 0.45, True)),
        ("Naibbe_Latin_BifolioKey", build_naibbe_bifolio_corpus(latin_letters, zl_para, glyph_map, unigram_glyphs, rng, 1.1, 0.45, False)),
        ("Cipher_BifSyllabic_Dante", build_bifolio_syllabic_cipher(dante_words, zl_para, rng, 1.1, 0.45)),
        ("Cipher_BifSyllabic_Latin", build_bifolio_syllabic_cipher(latin_words, zl_para, rng, 1.1, 0.45)),
        ("Latin_Cappelli_BifDrift", build_cappelli_bifolio_latin(latin_words, zl_para, rng)),
        ("Timm_Bifolio_LowCopy", build_timm_bifolio_selfcitation(zl_para, zl_para, rng, 0.04, 0.78, True)),
        ("Timm_Bifolio_HiCopy", build_timm_bifolio_selfcitation(zl_para, zl_para, rng, 0.14, 0.72, True)),
        ("Rugg_2D_Static", build_rugg_2d_bifolio_grille(zl_para, zl_para, rng, 0.0, 0.0, False, 0.08)),
        ("Rugg_2D_Bifolio_LinePos", build_rugg_2d_bifolio_grille(zl_para, zl_para, rng, 0.85, 0.35, True, 0.08)),
        ("Italian_Dante_14c", pack_tokens_to_template(dante_words, zl_para)),
        ("Latin_CaesarApicius", pack_tokens_to_template(latin_words, zl_para)),
    ]

    full_rows = []
    for nm, corp in corpora:
        r = evaluate_corpus(nm, corp, group_key="quire", eval_stars_macro=True)
        assert r["kraft_err"] < 1e-12, f"Kraft violation on {nm}: {r['kraft_err']}"
        full_rows.append(r)
        print(
            f"  {r['name']:24s} | H2={r['H2']:.3f} c3<S={r['c3_lt_slot']:>5s} c5<4={r['c5_lt_c4']:>5s} "
            f"d34={r['d34']:+.3f} dHw*={r['dH_word']:.3f} | Sub|W={r['sub_given_wc']:+.3f} W|Sub={r['wc_given_sub']:+.3f} | "
            f"Iex={r['stars_I_ex']:.3f} KW50={r['stars_kw50']:.3f} C-F={r['stars_CF_c2']:+.3f}"
        )
    add_pareto_distances(full_rows)
    for r in full_rows:
        print(f"    -> {r['name']:24s}: Gates={r['n_gates_pass']}/8 | ParetoL2={r['pareto_l2']:.3f} | Fails={r['failed_gates']}")

    # Zero-Wrap Matched 6-Bifolio Arena for Published Timm-Schinner (2020)
    print("\n--- Zero-Wrap 6-Bifolio Arena (Stars_B Geometry, Zero Repetition) ---")
    stars_raw = [r for r in zl_para if r["quire"] == "T" and r["section"] == "S"]
    # Trim cleanly to <= len(timm_pub_toks) tokens while keeping all 6 bifolios & zero wrap-around
    stars_tpl = []
    acc_st = 0
    for r in stars_raw:
        if acc_st + len(r["tokens"]) > len(timm_pub_toks):
            break
        stars_tpl.append(r)
        acc_st += len(r["tokens"])
    n_st = acc_st
    assert n_st <= len(timm_pub_toks) and n_st >= 10000, f"Unexpected matched slice {n_st}"
    zw_corpora = [
        ("ZW_Voynich_ZL3b_StarsB", stars_tpl),
        ("ZW_Timm_Published_2020", pack_tokens_to_template(timm_pub_toks[:n_st], stars_tpl)),
        ("ZW_Naibbe_Pliny_Pub", pack_tokens_to_template(pliny_raw[:n_st], stars_tpl)),
        ("ZW_Italian_Dante_14c", pack_tokens_to_template(dante_words[:n_st], stars_tpl)),
    ]
    zw_rows = []
    for nm, corp in zw_corpora:
        r = evaluate_corpus(nm, corp, group_key="bifolio", eval_stars_macro=False)
        zw_rows.append(r)
        print(
            f"  {r['name']:24s} | H2={r['H2']:.3f} c3<S={r['c3_lt_slot']:>5s} c5<4={r['c5_lt_c4']:>5s} "
            f"d34={r['d34']:+.3f} dHw*={r['dH_word']:.3f} | EX/ED1={r['int_ex_z']:+.1f}/{r['int_ed1_z']:+.1f} | "
            f"Sub|W={r['sub_given_wc']:+.3f} W|Sub={r['wc_given_sub']:+.3f} | Iex={r['stars_I_ex']:.3f} KW50={r['stars_kw50']:.3f}"
        )
    return {"full_16q": full_rows, "zero_wrap_starsB": zw_rows}


# ---------------------------------------------------------------------------
# Visual Feature Extraction (Clean Gaussian 500px) + Exp 2 & Exp 3
# ---------------------------------------------------------------------------
def extract_clean_500(img_path):
    bgr = cv2.imread(img_path)
    if bgr is None: return None
    H, W = bgr.shape[:2]
    crop = bgr[int(0.05 * H):int(0.95 * H), int(0.06 * W):int(0.94 * W)]
    ch, cw = crop.shape[:2]
    lab = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(crop, cv2.COLOR_BGR2HSV).astype(np.float32)
    gray = cv2.cvtColor(crop, cv2.COLOR_BGR2GRAY).astype(np.float32)
    L, A, B = lab[:, :, 0], lab[:, :, 1], lab[:, :, 2]
    valid = L > 45.0
    if valid.sum() < 1000: return None
    med_L, med_A, med_B = float(np.median(L[valid])), float(np.median(A[valid])), float(np.median(B[valid]))
    chroma = np.sqrt((A - med_A) ** 2 + (B - med_B) ** 2)
    paint_raw = valid & ((chroma > 14.0) | ((hsv[:, :, 1] > 78.0) & (L < med_L - 8.0)))
    k5 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5))
    k9 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (9, 9))
    mask_paint = cv2.morphologyEx(cv2.morphologyEx(paint_raw.astype(np.uint8), cv2.MORPH_CLOSE, k5), cv2.MORPH_OPEN, np.ones((3, 3), np.uint8))
    mask_paint_dil = cv2.dilate(mask_paint, k9) > 0

    bg = cv2.GaussianBlur(gray, (31, 31), 0)
    diff = bg - gray
    ink_cand = valid & (~mask_paint_dil) & (diff > 16.0)
    n_cc, labels, stats, _ = cv2.connectedComponentsWithStats(ink_cand.astype(np.uint8), connectivity=8)
    mask_ink = np.zeros((ch, cw), dtype=np.uint8)
    cc_h, cc_w, cc_ar, cc_sol = [], [], [], []
    for i in range(1, n_cc):
        x, y, w, h, area = stats[i]
        if 4 <= area <= 260 and 3 <= h <= 30 and 2 <= w <= 36:
            mask_ink[labels == i] = 1
            cc_h.append(h / ch); cc_w.append(w / cw)
            cc_ar.append(h / max(w, 1.0)); cc_sol.append(area / max(w * h, 1.0))
    if mask_ink.sum() < 80 or len(cc_h) < 15: return None
    mask_ink_dil = cv2.dilate(mask_ink, k9) > 0
    mask_parch = valid & (~mask_paint_dil) & (~mask_ink_dil) & (np.abs(diff) < 12.0)
    if mask_parch.sum() < 500:
        mask_parch = valid & (~mask_paint_dil) & (~mask_ink_dil)

    gx = cv2.Sobel(gray, cv2.CV_32F, 1, 0, ksize=3)
    gy = cv2.Sobel(gray, cv2.CV_32F, 0, 1, ksize=3)
    mag = np.hypot(gx, gy)
    ang = (np.degrees(np.arctan2(gy, gx)) + 180.0) % 180.0
    ink_edge = cv2.dilate(mask_ink, np.ones((3, 3), np.uint8)) > 0
    hog, _ = np.histogram(ang[ink_edge], bins=12, range=(0.0, 180.0), weights=mag[ink_edge])
    hog = (hog / (hog.sum() + 1e-9)).tolist()
    dt = cv2.distanceTransform(mask_ink, cv2.DIST_L2, 3)
    sw = dt[mask_ink > 0] * 2.0
    v_cc = [float(np.median(cc_h)), float(np.percentile(cc_h, 75) - np.percentile(cc_h, 25)),
            float(np.median(cc_w)), float(np.median(cc_ar)), float(np.median(cc_sol))]
    v_geom = hog + [float(np.median(sw)), float(np.percentile(sw, 75) - np.percentile(sw, 25)), float(np.percentile(sw, 90))] + v_cc

    hproj = mask_ink.sum(axis=1).astype(np.float32)
    hc = hproj - hproj.mean()
    ac = np.correlate(hc, hc, mode="full")[len(hc) - 1:]
    ac = ac / (ac[0] + 1e-9)
    lag_lo, lag_hi = max(5, int(0.008 * ch)), min(len(ac) - 1, int(0.055 * ch))
    seg = ac[lag_lo:lag_hi]; bi = int(np.argmax(seg))
    ys, xs = np.where(mask_ink > 0)
    v_pitch = [(lag_lo + bi) / float(ch), float(seg[bi]), float(np.percentile(ys, 95) - np.percentile(ys, 5)) / ch,
               float(np.percentile(xs, 5)) / cw, float(np.percentile(xs, 95)) / cw, float(mask_ink.mean())]

    pL, pA, pB = float(np.mean(L[mask_parch])), float(np.mean(A[mask_parch])), float(np.mean(B[mask_parch]))
    im = mask_ink > 0
    dL = pL - L[im]; dA = A[im] - pA; dB = B[im] - pB
    bf = crop.astype(np.float32)
    v_ink = [float(np.mean(dL)), float(np.std(dL)), float(np.mean(dA)), float(np.mean(dB)), float(np.percentile(dL, 90)),
             float(np.mean(bf[:, :, 2][mask_parch]) - np.mean(bf[:, :, 2][im])),
             float(np.mean(bf[:, :, 1][mask_parch]) - np.mean(bf[:, :, 1][im])),
             float(np.mean(bf[:, :, 0][mask_parch]) - np.mean(bf[:, :, 0][im]))]
    v_parch = [pL, float(np.std(L[mask_parch])), pA, float(np.std(A[mask_parch])), pB, float(np.std(B[mask_parch]))]
    pm = mask_paint > 0; pf = float(pm.sum() / valid.sum())
    if pm.sum() > 30:
        Hp, Sp = hsv[:, :, 0][pm], hsv[:, :, 1][pm]; py, px = np.where(pm)
        v_illus = [pf, float(((Hp >= 32) & (Hp <= 88) & (Sp > 35)).sum() / valid.sum()),
                   float(((Hp > 88) & (Hp <= 135) & (Sp > 35)).sum() / valid.sum()),
                   float((((Hp <= 16) | (Hp >= 165)) & (Sp > 40)).sum() / valid.sum()),
                   float(((Hp > 16) & (Hp < 32) & (Sp > 40)).sum() / valid.sum()),
                   float(np.mean(L[pm])), float(np.mean(A[pm])), float(np.mean(B[pm])),
                   float(np.mean(py) / ch), float(np.mean(px) / cw)]
    else:
        v_illus = [pf, 0.0, 0.0, 0.0, 0.0, pL, pA, pB, 0.5, 0.5]
    return {"hog": hog, "cc": v_cc, "geom": v_geom, "pitch": v_pitch, "ink": v_ink, "parch": v_parch, "illus": v_illus, "hand": v_geom + v_pitch + v_ink}


def build_folio_meta_and_toks(zl_path):
    meta, lines = parse_ivtff(zl_path)
    fol_toks = defaultdict(list)
    for r in lines:
        fol_toks[r["folio"]].extend(r["tokens"])
    for base in ("f67r", "f67v", "f68r", "f68v"):
        subs = [f for f in meta if f.startswith(base)]
        if subs and base not in meta:
            meta[base] = dict(meta[subs[0]])
            for sf in subs:
                fol_toks[base].extend(fol_toks[sf])
    return meta, fol_toks


def build_text_vecs(fids, fol_toks):
    c2v = {}
    for f in fids:
        cc = Counter(("^" + w + "$")[i:i + 2] for w in fol_toks[f] for i in range(len(w) + 1))
        nrm = math.sqrt(sum(v * v for v in cc.values())) or 1.0
        c2v[f] = {k: v / nrm for k, v in cc.items()}
    df = Counter(w for f in fids for w in set(fol_toks[f]))
    N = len(fids); tfv = {}
    for f in fids:
        tc = Counter(fol_toks[f])
        v = {w: (1.0 + math.log(c)) * math.log((N + 1.0) / (df[w] + 1.0)) for w, c in tc.items()}
        nrm = math.sqrt(sum(x * x for x in v.values())) or 1.0
        tfv[f] = {k: x / nrm for k, x in v.items()}
    return c2v, tfv


def run_exp2_paleography(meta, vis500):
    print("\n================ EXP 2: CROSS-SECTION MULTI-SCRIBE VISUAL PALEOGRAPHY ================")
    rng = np.random.default_rng(RNG_SEED)
    fids = sorted(f for f in vis500 if f in meta and meta[f].get("H") in ("1", "2", "3", "4", "5") and meta[f].get("Q", "?") != "?")
    hands = np.array([int(meta[f]["H"]) for f in fids])
    quires = np.array([meta[f]["Q"] for f in fids])
    secs = np.array([meta[f].get("I", "?") for f in fids])
    print(f"Dataset: {len(fids)} canvases, {len(set(quires))} quires, Hand counts={dict(sorted(Counter(hands.tolist()).items()))}")

    res_2a = {}
    for fn in ("hand", "geom", "pitch", "ink", "parch", "illus"):
        X = np.array([vis500[f][fn] for f in fids], dtype=float)
        yp = np.zeros_like(hands)
        for q in sorted(set(quires)):
            te = quires == q; tr = ~te
            if len(set(hands[tr])) < 2: continue
            clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=1000, class_weight="balanced"))
            clf.fit(X[tr], hands[tr]); yp[te] = clf.predict(X[te])
        acc = accuracy_score(hands, yp); mf1 = f1_score(hands, yp, average="macro")
        per_h = {f"H{h}": round(float(f1_score(hands == h, yp == h)), 3) for h in (1, 2, 3, 4, 5)}
        nulls = []
        for _ in range(30):
            yh = rng.permutation(hands); ypn = np.zeros_like(yh)
            for q in sorted(set(quires)):
                te = quires == q; tr = ~te
                if len(set(yh[tr])) < 2: continue
                clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=500, class_weight="balanced"))
                clf.fit(X[tr], yh[tr]); ypn[te] = clf.predict(X[te])
            nulls.append(f1_score(yh, ypn, average="macro"))
        res_2a[fn] = {"acc": round(acc, 4), "macro_f1": round(mf1, 4), "null_f1_mean": round(float(np.mean(nulls)), 4), "null_f1_sd": round(float(np.std(nulls)), 4), **per_h}
        print(f"  2A 5-Scribe LOQO [{fn:5s}]: Acc={acc:.3f} MacroF1={mf1:.3f} (null={np.mean(nulls):.3f}+-{np.std(nulls):.3f}) {per_h}")

    # 2B-1: Zero-Shot Herbal (H1 vs H2) -> Non-Herbal (Balneo H2, Pharma H1, Stars H3, f58, Astro/Zodiac H4)
    tr_idx = [i for i in range(len(fids)) if secs[i] == "H" and hands[i] in (1, 2)]
    grps = {
        "Balneo_H2": [i for i in range(len(fids)) if secs[i] == "B" and hands[i] == 2],
        "Pharma_H1": [i for i in range(len(fids)) if secs[i] == "P" and hands[i] == 1],
        "Stars_H3": [i for i in range(len(fids)) if secs[i] == "S" and hands[i] == 3 and quires[i] == "T"],
        "f58_H3": [i for i, f in enumerate(fids) if f in ("f58r", "f58v")],
        "AstroZod_H4": [i for i in range(len(fids)) if hands[i] == 4],
    }
    res_2b1 = {}
    for fn in ("hand", "geom", "pitch", "ink", "parch", "illus"):
        X = np.array([vis500[f][fn] for f in fids], dtype=float)
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=1000, class_weight="balanced"))
        clf.fit(X[tr_idx], (hands[tr_idx] == 2).astype(int))
        p2 = clf.predict_proba(X)[:, 1]
        bp_idx = grps["Balneo_H2"] + grps["Pharma_H1"]
        bp_y = [1] * len(grps["Balneo_H2"]) + [0] * len(grps["Pharma_H1"])
        row = {
            "Balneo_vs_Pharma_AUC": round(float(roc_auc_score(bp_y, p2[bp_idx])), 4),
            "Balneo_vs_Pharma_Acc": round(float(accuracy_score(bp_y, (p2[bp_idx] >= 0.5).astype(int))), 4),
        }
        for gn, gi in grps.items():
            row[gn + "_P2"] = round(float(np.mean(p2[gi])), 4)
        res_2b1[fn] = row
        print(f"  2B-1 Herbal->NonHerbal [{fn:5s}]: Balneo(H2)={row['Balneo_H2_P2']:.3f} Pharma(H1)={row['Pharma_H1_P2']:.3f} AUC={row['Balneo_vs_Pharma_AUC']:.3f} | Stars(H3)={row['Stars_H3_P2']:.3f} f58={row['f58_H3_P2']:.3f} Astro(H4)={row['AstroZod_H4_P2']:.3f}")

    # 2B-2: Currier-B-Only Scribe Split: Train Balneo(H2) vs Stars(H3) -> Zero-Shot Herbal H2 vs Non-T H3
    tr_b = [i for i in range(len(fids)) if (quires[i] == "M" and hands[i] == 2) or (quires[i] == "T" and hands[i] == 3)]
    te_h2 = [i for i in range(len(fids)) if secs[i] == "H" and hands[i] == 2]
    te_h3 = [i for i in range(len(fids)) if quires[i] != "T" and hands[i] == 3]
    te_h5 = [i for i in range(len(fids)) if hands[i] == 5]
    res_2b2 = {}
    for fn in ("hand", "geom", "pitch", "ink", "parch", "illus"):
        X = np.array([vis500[f][fn] for f in fids], dtype=float)
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=1000, class_weight="balanced"))
        clf.fit(X[tr_b], (hands[tr_b] == 3).astype(int))
        p3 = clf.predict_proba(X)[:, 1]
        y_te = [0] * len(te_h2) + [1] * len(te_h3)
        p_te = list(p3[te_h2]) + list(p3[te_h3])
        res_2b2[fn] = {
            "AUC_Herbal_H2_vs_H3": round(float(roc_auc_score(y_te, p_te)), 4),
            "Herbal_H2_P3": round(float(np.mean(p3[te_h2])), 4),
            "NonT_H3_P3": round(float(np.mean(p3[te_h3])), 4),
            "f58_mean_P3": round(float(np.mean([p3[i] for i in te_h3 if fids[i] in ("f58r", "f58v")])), 4),
            "f65_94_mean_P3": round(float(np.mean([p3[i] for i in te_h3 if fids[i] not in ("f58r", "f58v")])), 4),
            "Hand5_P3": round(float(np.mean(p3[te_h5])), 4),
        }
        print(f"  2B-2 Balneo(H2)vsStars(H3)->Herbal [{fn:5s}]: AUC={res_2b2[fn]['AUC_Herbal_H2_vs_H3']:.3f} (H2={res_2b2[fn]['Herbal_H2_P3']:.3f}, f58={res_2b2[fn]['f58_mean_P3']:.3f}, f65/94={res_2b2[fn]['f65_94_mean_P3']:.3f})")

    return {"counts": dict(sorted(Counter(hands.tolist()).items())), "exp2a_5scribe_loqo": res_2a, "exp2b1_herbal_to_nonherbal": res_2b1, "exp2b2_currierB_H2_vs_H3": res_2b2}


def run_exp3_physical_bifolio_hog_trap(meta, fol_toks, vis500):
    print("\n================ EXP 3: PHYSICAL BIFOLIO COUPLING & HOG LEAKAGE TRAP ================")
    rng = np.random.default_rng(RNG_SEED)
    chars = list("acdefghiklmnopqrsty")
    blocks = {
        "Herbal_A_H1": [f for f in sorted(vis500) if f in meta and meta[f].get("I") == "H" and meta[f].get("L") == "A" and meta[f].get("H") == "1" and len(fol_toks[f]) >= 20],
        "Balneo_B_H2": [f for f in sorted(vis500) if f in meta and meta[f].get("Q") == "M" and meta[f].get("H") == "2" and len(fol_toks[f]) >= 20],
        "Stars_B_H3":  [f for f in sorted(vis500) if f in meta and meta[f].get("Q") == "T" and meta[f].get("H") == "3" and len(fol_toks[f]) >= 20],
    }
    res_rows = []
    for bname, fids in blocks.items():
        n = len(fids)
        c2v, _ = build_text_vecs(fids, fol_toks)
        M_c2 = np.zeros((n, n))
        sameQ = np.zeros((n, n), dtype=bool); conj = np.zeros((n, n), dtype=bool); nonc = np.zeros((n, n), dtype=bool)
        q_grp = defaultdict(list)
        for i, f in enumerate(fids): q_grp[meta[f].get("Q")].append(i)
        for i in range(n):
            for j in range(i + 1, n):
                M_c2[i, j] = M_c2[j, i] = sum(v * c2v[fids[j]].get(k, 0.0) for k, v in c2v[fids[i]].items())
                if meta[fids[i]].get("Q") == meta[fids[j]].get("Q") and leaf_num(fids[i])[0] != leaf_num(fids[j])[0]:
                    sameQ[i, j] = True
                    if meta[fids[i]].get("B") == meta[fids[j]].get("B"): conj[i, j] = True
                    else: nonc[i, j] = True

        # Prepare 3-PC Out-of-Fold Residualized HOG (zero in-sample overfitting!)
        X_hog = np.array([vis500[f]["hog"] for f in fids], dtype=float)
        X_hog = (X_hog - X_hog.mean(0)) / (X_hog.std(0) + 1e-8)
        X_chr = np.zeros((n, len(chars)))
        for i, f in enumerate(fids):
            cc = Counter("".join(fol_toks[f])); tot = sum(cc.values()) or 1
            for j, c in enumerate(chars): X_chr[i, j] = cc[c] / tot
        X_chr = (X_chr - X_chr.mean(0)) / (X_chr.std(0) + 1e-8)
        Z3 = PCA(n_components=3, random_state=42).fit_transform(X_chr)
        preds = np.zeros_like(X_hog)
        for tr, te in KFold(n_splits=5, shuffle=True, random_state=42).split(Z3):
            preds[te] = Ridge(alpha=2.0).fit(Z3[tr], X_hog[tr]).predict(Z3[te])
        X_hog_res = X_hog - preds
        oof_r2 = float(1.0 - np.sum(X_hog_res ** 2) / np.sum(X_hog ** 2))

        feat_mats = {
            "V_parch": np.array([vis500[f]["parch"] for f in fids], dtype=float),
            "V_ink": np.array([vis500[f]["ink"] for f in fids], dtype=float),
            "V_pitch": np.array([vis500[f]["pitch"] for f in fids], dtype=float),
            "V_hog_raw": X_hog,
            "V_hog_oof_res": X_hog_res,
            "V_hand": np.array([vis500[f]["hand"] for f in fids], dtype=float),
        }
        print(f"\n--- {bname} (n={n}, sameQ={sameQ.sum()}, conj={conj.sum()}, nonc={nonc.sum()}, 3PC_OOF_R2={oof_r2:+.3f}) ---")
        for fname, Xraw in feat_mats.items():
            X = (Xraw - Xraw.mean(0)) / (Xraw.std(0) + 1e-8)
            Xn = X / (np.linalg.norm(X, axis=1, keepdims=True) + 1e-9)
            Mv = Xn @ Xn.T
            obs_b = float(Mv[conj].mean() - Mv[nonc].mean())
            obs_r = float(spearmanr(Mv[sameQ], M_c2[sameQ])[0])
            obs_r_nc = float(spearmanr(Mv[nonc], M_c2[nonc])[0])
            nb, nr = [], []
            for _ in range(1000):
                p = np.arange(n)
                for idxs in q_grp.values(): p[idxs] = rng.permutation(idxs)
                Mp = Mv[np.ix_(p, p)]
                nb.append(float(Mp[conj].mean() - Mp[nonc].mean()))
                nr.append(float(spearmanr(Mp[sameQ], M_c2[sameQ])[0]))
            pb = (sum(x >= obs_b for x in nb) + 1) / 1001.0
            pr = (sum(x >= obs_r for x in nr) + 1) / 1001.0
            row = {
                "block": bname, "n_fol": n, "feature": fname,
                "bif_diff": round(obs_b, 4), "bif_perm_p": round(pb, 4),
                "mantel_sameQ_rho": round(obs_r, 4), "mantel_perm_p": round(pr, 4),
                "nonconj_rho": round(obs_r_nc, 4), "oof_3pc_r2": round(oof_r2, 4) if "hog" in fname else None,
            }
            res_rows.append(row)
            print(f"  [{fname:13s}] BifDiff={obs_b:+.4f}(p={pb:.4f}) | WithinQ Mantel rho={obs_r:+.4f}(p={pr:.4f}) | NonConj rho={obs_r_nc:+.4f}")
    return res_rows


# ---------------------------------------------------------------------------
# Exp 4: 900px Quire T Stars & Quire M Balneo Multimodal Alignment
# ---------------------------------------------------------------------------
def run_exp4_nonherbal_900px(data_dir):
    print("\n================ EXP 4: 900px QUIRE T (STARS) & QUIRE M (BALNEO) ALIGNMENT ================")
    meta, lines = parse_ivtff(os.path.join(data_dir, "ZL3b-n.txt"))
    fol_toks = defaultdict(list)
    fol_lines_cnt = defaultdict(int)
    fol_paras = defaultdict(list)
    cur_fid = cur_p = None
    for r in lines:
        fid = r["folio"]
        fol_toks[fid].extend(r["tokens"])
        if r["quire"] == "T" and r["section"] == "S" and r["is_para"]:
            l_idx = fol_lines_cnt[fid]
            fol_lines_cnt[fid] += 1
            if r["is_pstart"] or cur_fid != fid or cur_p is None:
                cur_fid = fid
                cur_p = {"folio": fid, "bifolio": r["bifolio"], "start_line": l_idx, "n_lines": 1, "tokens": list(r["tokens"]), "first_tok": r["tokens"][0]}
                fol_paras[fid].append(cur_p)
            else:
                cur_p["tokens"].extend(r["tokens"]); cur_p["n_lines"] += 1

    # 4A: Quire T Red-Anchor Star Detector & y-Aligned Paragraph Audit
    t_fids = sorted(f for f in fol_paras if os.path.exists(os.path.join(data_dir, "iiif_900", f"{f}.jpg")))
    aligned_pairs = []
    b6_orph = b6_tot = b15_orph = b15_tot = 0
    same_adj = tot_adj = total_red_stars = total_all_stars = 0
    per_folio_T = []

    for f in t_fids:
        is_v = f.endswith("v")
        bgr = cv2.imread(os.path.join(data_dir, "iiif_900", f"{f}.jpg"))
        H, W = bgr.shape[:2]
        lab = cv2.cvtColor(bgr, cv2.COLOR_BGR2LAB).astype(np.float32)
        gray = cv2.cvtColor(bgr, cv2.COLOR_BGR2GRAY).astype(np.float32)
        L, A = lab[:, :, 0], lab[:, :, 1]

        mid_g = gray[:, 280:720]; mid_L = L[:, 280:720]; mid_A = A[:, 280:720]
        mid_diff = cv2.GaussianBlur(mid_g, (45, 45), 0) - mid_g
        mid_ink = (mid_diff > 18.0) & (mid_L > 45.0)
        med_A = float(np.median(mid_A[(mid_diff < 12.0) & (mid_L > 130.0)]))
        ink_rows = np.where(mid_ink.mean(axis=1) > 0.03)[0]
        ty0, ty1 = int(ink_rows[0]), int(ink_rows[-1])

        x0, x1 = (90, 240) if is_v else (40, 180)
        y0, y1 = max(20, ty0 - 30), min(H - 20, ty1 + 30)
        sub_g, sub_L, sub_A = gray[y0:y1, x0:x1], L[y0:y1, x0:x1], A[y0:y1, x0:x1]
        diff = cv2.GaussianBlur(sub_g, (45, 45), 0) - sub_g

        red_strong = (sub_A - med_A > 7.5) & (sub_L > 45.0) & (sub_L < 200.0)
        rc_m = cv2.morphologyEx(red_strong.astype(np.uint8), cv2.MORPH_CLOSE, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (7, 7)))
        n_rc, _, rstats, rcent = cv2.connectedComponentsWithStats(rc_m, connectivity=8)
        red_xs = []
        for i in range(1, n_rc):
            rx, ry, rw, rh, ra = rstats[i]
            if 8 <= rw <= 60 and 8 <= rh <= 60 and ra >= 45:
                if float(np.percentile(sub_L[max(0, ry - 6):min(sub_L.shape[0], ry + rh + 6), max(0, rx - 6):min(sub_L.shape[1], rx + rw + 6)], 85)) > 135.0:
                    red_xs.append(float(rcent[i][0]))
        best_x = float(np.median(red_xs)) if len(red_xs) >= 2 else (55.0 if not is_v else 85.0)

        sx0, sx1 = max(0, int(best_x) - 24), min(x1 - x0, int(best_x) + 24)
        s_diff, s_L, s_A = diff[:, sx0:sx1], sub_L[:, sx0:sx1], sub_A[:, sx0:sx1]
        mask = (((s_diff > 14.0) & (s_L > 45.0)) | ((s_A - med_A > 6.5) & (s_L > 45.0) & (s_L < 205.0))).astype(np.uint8)
        closed = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5)))
        n_cc, _, stats, _ = cv2.connectedComponentsWithStats(closed, connectivity=8)

        stars = []
        for i in range(1, n_cc):
            x, y, w, h, area = stats[i]
            if w < 16 or h < 16 or area < 130 or h > 115: continue
            if float(np.percentile(s_diff[y:y + h, x:x + w], 95)) < 24.0 or int(mask[y:y + h, x:x + w].sum()) < 80: continue
            head_h = min(h, 38)
            cy0, cy1 = y + head_h // 5, max(y + head_h // 5 + 4, y + (4 * head_h) // 5)
            cx0, cx1 = x + w // 4, max(x + w // 4 + 4, x + (3 * w) // 4)
            core_A = float(np.mean(s_A[cy0:cy1, cx0:cx1] - med_A))
            red_cnt = int(((s_A[y:y + head_h, x:x + w] - med_A > 6.5) & (s_L[y:y + head_h, x:x + w] < 205.0)).sum())
            y_rel = (y0 + y + head_h / 2.0 - ty0) / max(ty1 - ty0, 1.0)
            stars.append({"y_rel": y_rel, "area": int(area), "core_dA": core_A, "red_px": red_cnt, "is_red": bool(core_A > 3.5 and red_cnt >= 35)})
        stars.sort(key=lambda d: d["y_rel"])
        dedup = []
        for s in stars:
            if dedup and abs(s["y_rel"] - dedup[-1]["y_rel"]) < 0.022:
                if s["area"] > dedup[-1]["area"]: dedup[-1] = s
            else:
                dedup.append(s)

        total_all_stars += len(dedup)
        total_red_stars += sum(s["is_red"] for s in dedup)
        for i in range(len(dedup) - 1):
            same_adj += int(dedup[i]["is_red"] == dedup[i + 1]["is_red"]); tot_adj += 1

        nL = max(fol_lines_cnt[f] - 1, 1)
        used = set()
        for p in fol_paras[f]:
            py = p["start_line"] / nL
            bj, bd = -1, 999.0
            for j, s in enumerate(dedup):
                if j in used: continue
                d = abs(s["y_rel"] - py)
                if d < bd: bd, bj = d, j
            if bj >= 0 and bd < 0.048:
                used.add(bj)
                aligned_pairs.append((f, meta[f].get("B", "?"), dedup[bj], p, bd))
        unm = len(dedup) - len(used)
        if meta[f].get("B") == "6": b6_orph += unm; b6_tot += len(dedup)
        else: b15_orph += unm; b15_tot += len(dedup)
        per_folio_T.append({"folio": f, "bifolio": meta[f].get("B", "?"), "n_para": len(fol_paras[f]), "n_stars": len(dedup), "n_aligned": len(used), "n_red": sum(s["is_red"] for s in dedup)})

    # Exact statistical tests on Quire T
    p_red_all = total_red_stars / max(total_all_stars, 1)
    exp_same = p_red_all ** 2 + (1.0 - p_red_all) ** 2
    alt_res = binomtest(same_adj, tot_adj, exp_same, alternative="less")
    alt_z = (same_adj / tot_adj - exp_same) / math.sqrt(exp_same * (1.0 - exp_same) / tot_adj)
    _, p_b6 = fisher_exact([[b6_orph, b6_tot - b6_orph], [b15_orph, b15_tot - b15_orph]])

    red_ps = [x for x in aligned_pairs if x[2]["is_red"]]
    pln_ps = [x for x in aligned_pairs if not x[2]["is_red"]]
    para_tests = []
    for label, fn in [
        ("ParaLen_tok", lambda p: len(p["tokens"])),
        ("ParaLen_lines", lambda p: p["n_lines"]),
        ("First_pf", lambda p: int(p["first_tok"][0] in "pf")),
        ("First_tk", lambda p: int(p["first_tok"][0] in "tk")),
        ("qo_rate", lambda p: sum(w.startswith("qo") for w in p["tokens"]) / len(p["tokens"])),
        ("edy_rate", lambda p: sum(w.endswith("edy") for w in p["tokens"]) / len(p["tokens"])),
        ("aiin_rate", lambda p: sum(w.endswith("aiin") for w in p["tokens"]) / len(p["tokens"])),
        ("ol_rate", lambda p: sum(w == "ol" or w.endswith("ol") for w in p["tokens"]) / len(p["tokens"])),
        ("chsh_rate", lambda p: sum(w.startswith(("ch", "sh")) for w in p["tokens"]) / len(p["tokens"])),
        ("d_init_rate", lambda p: sum(w.startswith("d") for w in p["tokens"]) / len(p["tokens"])),
    ]:
        vr = [fn(x[3]) for x in red_ps]; vp = [fn(x[3]) for x in pln_ps]
        _, pmw = mannwhitneyu(vr, vp)
        rc, pc = spearmanr([x[2]["core_dA"] for x in aligned_pairs], [fn(x[3]) for x in aligned_pairs])
        para_tests.append({
            "metric": label, "red_mean": round(float(np.mean(vr)), 4), "plain_mean": round(float(np.mean(vp)), 4),
            "mw_p": round(float(pmw), 4), "core_dA_rho": round(float(rc), 4), "core_dA_p": round(float(pc), 4),
        })
    print(f"  4A Quire T: {len(aligned_pairs)} y-aligned star<->para pairs (Red={len(red_ps)}, Plain={len(pln_ps)})")
    print(f"     Decorative Alternation: adj_same={same_adj}/{tot_adj} ({same_adj/tot_adj:.3f}) vs exp={exp_same:.3f} (z={alt_z:+.2f}, p={alt_res.pvalue:.2e})")
    print(f"     Innermost B=6 Orphan Stars: {b6_orph}/{b6_tot} ({b6_orph/b6_tot:.1%}) vs Outer B=1..5: {b15_orph}/{b15_tot} ({b15_orph/b15_tot:.1%}), Fisher p={p_b6:.2e}")
    print(f"     Significant paragraph metrics (p<0.05): {sum(t['mw_p'] < 0.05 for t in para_tests)}/{len(para_tests)}")

    # 4B: Quire M (Balneo, 19 folios @ 900px)
    m_fids = sorted(f for f in meta if meta[f].get("Q") == "M" and meta[f].get("I") == "B" and os.path.exists(os.path.join(data_dir, "iiif_900", f"{f}.jpg")) and len(fol_toks[f]) >= 50)
    m_rows = []
    for f in m_fids:
        bgr = cv2.imread(os.path.join(data_dir, "iiif_900", f"{f}.jpg"))
        H, W = bgr.shape[:2]
        crop = bgr[int(0.05 * H):int(0.95 * H), int(0.05 * W):int(0.95 * W)]
        ch, cw = crop.shape[:2]
        lab = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
        hsv = cv2.cvtColor(crop, cv2.COLOR_BGR2HSV).astype(np.float32)
        L, A, B = lab[:, :, 0], lab[:, :, 1], lab[:, :, 2]
        valid = L > 45.0; med_A, med_B, med_L = float(np.median(A[valid])), float(np.median(B[valid])), float(np.median(L[valid]))
        chroma = np.sqrt((A - med_A) ** 2 + (B - med_B) ** 2)
        paint = valid & ((chroma > 13.0) | ((hsv[:, :, 1] > 72.0) & (L < med_L - 8.0)))
        Hv, Sv = hsv[:, :, 0], hsv[:, :, 1]; vsum = float(valid.sum())
        gf = float((paint & (Hv >= 34) & (Hv <= 88) & (Sv > 32)).sum() / vsum)
        bf_ = float((paint & (Hv > 88) & (Hv <= 135) & (Sv > 30)).sum() / vsum)
        rf = float((paint & ((Hv <= 24) | (Hv >= 160)) & (Sv > 38)).sum() / vsum)
        pf = float(paint.sum() / vsum)
        bands = [float(paint[int(k * ch / 4):int((k + 1) * ch / 4)].sum() / max(valid[int(k * ch / 4):int((k + 1) * ch / 4)].sum(), 1)) for k in range(4)]
        toks = fol_toks[f]; nt = len(toks)
        m_rows.append({
            "folio": f, "bifolio": meta[f].get("B", "?"),
            "paint_frac": round(pf, 4), "green_frac": round(gf, 4), "blue_frac": round(bf_, 4),
            "green_over_gb": round(gf / max(gf + bf_, 1e-6), 4),
            "qo_rate": round(sum(w.startswith("qo") for w in toks) / nt, 4),
            "edy_rate": round(sum(w.endswith("edy") for w in toks) / nt, 4),
            "vec": [pf, gf, bf_, rf, gf / max(gf + bf_, 1e-6)] + bands,
        })

    # 1,000-perm Mantel & bifolio test on Quire M
    rng = np.random.default_rng(RNG_SEED)
    mc2, mtf = build_text_vecs([r["folio"] for r in m_rows], fol_toks)
    nM = len(m_rows)
    Vb = np.array([r["vec"] for r in m_rows], dtype=float)
    Vb = (Vb - Vb.mean(0)) / (Vb.std(0) + 1e-8)
    D_bal = squareform(pdist(Vb))
    D_gb = squareform(pdist(np.array([[r["green_frac"], r["blue_frac"], r["green_over_gb"]] for r in m_rows])))
    D_c2 = np.zeros((nM, nM)); D_tf = np.zeros((nM, nM))
    conj_m = np.zeros((nM, nM), dtype=bool); nonc_m = np.zeros((nM, nM), dtype=bool)
    for i in range(nM):
        for j in range(i + 1, nM):
            D_c2[i, j] = D_c2[j, i] = 1.0 - sum(v * mc2[m_rows[j]["folio"]].get(k, 0.0) for k, v in mc2[m_rows[i]["folio"]].items())
            D_tf[i, j] = D_tf[j, i] = 1.0 - sum(v * mtf[m_rows[j]["folio"]].get(k, 0.0) for k, v in mtf[m_rows[i]["folio"]].items())
            if leaf_num(m_rows[i]["folio"])[0] != leaf_num(m_rows[j]["folio"])[0]:
                if m_rows[i]["bifolio"] == m_rows[j]["bifolio"]: conj_m[i, j] = True
                else: nonc_m[i, j] = True
    iu = np.triu_indices(nM, 1)
    r_bc2 = float(spearmanr(D_bal[iu], D_c2[iu])[0])
    r_btf = float(spearmanr(D_bal[iu], D_tf[iu])[0])
    r_gc2 = float(spearmanr(D_gb[iu], D_c2[iu])[0])
    n_bc2, n_btf, n_gc2 = [], [], []
    for _ in range(1000):
        p = rng.permutation(nM)
        n_bc2.append(spearmanr(D_bal[np.ix_(p, p)][iu], D_c2[iu])[0])
        n_btf.append(spearmanr(D_bal[np.ix_(p, p)][iu], D_tf[iu])[0])
        n_gc2.append(spearmanr(D_gb[np.ix_(p, p)][iu], D_c2[iu])[0])
    p_bc2 = (sum(x >= r_bc2 for x in n_bc2) + 1) / 1001.0
    p_btf = (sum(x >= r_btf for x in n_btf) + 1) / 1001.0
    p_gc2 = (sum(x >= r_gc2 for x in n_gc2) + 1) / 1001.0
    _, p_bif_gb = mannwhitneyu(D_gb[conj_m], D_gb[nonc_m], alternative="less")
    print(f"  4B Quire M (n={nM}): BalneoPaint<->Char2 rho={r_bc2:+.3f}(perm p={p_bc2:.3f}) | <->TFIDF rho={r_btf:+.3f}(p={p_btf:.3f}) | GreenBlue<->Char2 rho={r_gc2:+.3f}(p={p_gc2:.3f}) | Bifolio Pool Dist Conj={D_gb[conj_m].mean():.3f} vs NonConj={D_gb[nonc_m].mean():.3f}(p={p_bif_gb:.3f})")

    return {
        "quire_T": {
            "n_folios": len(t_fids), "n_aligned_pairs": len(aligned_pairs),
            "n_red_aligned": len(red_ps), "n_plain_aligned": len(pln_ps),
            "total_stars_detected": total_all_stars, "total_red_stars": total_red_stars,
            "adj_same_color": same_adj, "adj_total": tot_adj,
            "adj_same_frac": round(same_adj / max(tot_adj, 1), 4),
            "adj_exp_frac": round(exp_same, 4), "adj_alt_z": round(alt_z, 2), "adj_alt_p": float(f"{alt_res.pvalue:.3e}"),
            "b6_orphan_cnt": b6_orph, "b6_total_cnt": b6_tot, "b6_orphan_frac": round(b6_orph / max(b6_tot, 1), 4),
            "b15_orphan_cnt": b15_orph, "b15_total_cnt": b15_tot, "b15_orphan_frac": round(b15_orph / max(b15_tot, 1), 4),
            "b6_vs_b15_fisher_p": float(f"{p_b6:.3e}"),
            "paragraph_tests": para_tests, "per_folio": per_folio_T,
        },
        "quire_M": {
            "n_folios": nM,
            "mantel_paint_char2_rho": round(r_bc2, 4), "mantel_paint_char2_p": round(p_bc2, 4),
            "mantel_paint_tfidf_rho": round(r_btf, 4), "mantel_paint_tfidf_p": round(p_btf, 4),
            "mantel_gb_char2_rho": round(r_gc2, 4), "mantel_gb_char2_p": round(p_gc2, 4),
            "bif_gb_conj_dist": round(float(D_gb[conj_m].mean()), 4),
            "bif_gb_nonconj_dist": round(float(D_gb[nonc_m].mean()), 4),
            "bif_gb_mw_p": round(float(p_bif_gb), 4),
            "per_folio": [{k: v for k, v in r.items() if k != "vec"} for r in m_rows],
        },
    }


# ---------------------------------------------------------------------------
# Publication Figures (4 compact multi-panel PNGs, DPI=150)
# ---------------------------------------------------------------------------
def make_all_figures(summary, out_dir):
    plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5, "legend.fontsize": 7.5})

    # --- FIG 1: Historical Generative Mechanisms Pareto Frontier ---
    rows = summary["exp1"]["full_16q"]
    zw = summary["exp1"]["zero_wrap_starsB"]
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=150)

    def cat_color(nm):
        if nm.startswith("Voynich") or "Voynich" in nm: return "#1b5e20", "o", 70
        if "Naibbe" in nm: return "#c62828", "s", 55
        if "Cipher" in nm or "Cappelli" in nm: return "#6a1b9a", "^", 55
        if "Timm" in nm: return "#ef6c00", "D", 55
        if "Rugg" in nm: return "#00838f", "P", 65
        return "#455a64", "X", 55

    # 1A: d34 vs H2
    ax = axes[0, 0]
    for r in rows:
        c, m, sz = cat_color(r["name"])
        ax.scatter(r["H2"], r["d34"], c=c, marker=m, s=sz, edgecolors="k", linewidths=0.5, zorder=4)
    lbl_map = {
        "Voynich_ZL3b_All": ("ZL3b", (0.04, 0.05)),
        "Voynich_CurrierB": ("Currier B", (-0.08, 0.08)),
        "Naibbe_Pliny_Pub": ("Naibbe Pliny (Pub)", (0.04, -0.06)),
        "Naibbe_Dante_BifolioKey": ("Naibbe Bifolio", (0.04, -0.14)),
        "Cipher_BifSyllabic_Dante": ("Bif-Syllabic", (-0.35, 0.06)),
        "Timm_Bifolio_LowCopy": ("Timm Bifolio", (-0.35, 0.07)),
        "Rugg_2D_Bifolio_LinePos": ("Rugg 2D Bif", (0.04, -0.05)),
        "Italian_Dante_14c": ("Dante 14c", (-0.32, 0.07)),
        "Latin_CaesarApicius": ("Latin", (-0.28, 0.08)),
    }
    for r in rows:
        if r["name"] in lbl_map:
            tx, (dx, dy) = lbl_map[r["name"]]
            ax.annotate(tx, (r["H2"], r["d34"]), xytext=(r["H2"] + dx, r["d34"] + dy), fontsize=7.2, arrowprops=dict(arrowstyle="-", lw=0.4, color="#555"))
    ax.axhspan(-0.12, 0.14, color="#c8e6c9", alpha=0.25)
    ax.axvspan(1.85, 2.35, color="#c8e6c9", alpha=0.25)
    ax.set_xlabel("Within-Word Char Bigram Entropy H2 (bits)")
    ax.set_ylabel("Order 3->4 LOQO Cliff d34 (BPT)")
    ax.set_title("A. Order-4/5 Lookup Memorization vs Entropy H2")
    ax.grid(alpha=0.25)

    # 1B: Causal LOQO Sub|W vs W|Sub
    ax = axes[0, 1]
    for r in rows:
        c, m, sz = cat_color(r["name"])
        ax.scatter(r["wc_given_sub"], r["sub_given_wc"], c=c, marker=m, s=sz, edgecolors="k", linewidths=0.5, zorder=4)
    ax.axhline(0, color="#666", lw=0.8, ls="--")
    ax.axvline(0, color="#666", lw=0.8, ls="--")
    lims = [-0.08, 0.90]
    ax.plot(lims, lims, color="#888", lw=0.7, ls=":")
    lbl_b = {
        "Voynich_ZL3b_All": ("ZL3b", (0.04, 0.06)),
        "Voynich_IT2a_All": ("IT2a", (0.08, 0.01)),
        "Naibbe_Pliny_Pub": ("Naibbe Pliny", (0.06, -0.04)),
        "Naibbe_Dante_BifolioKey": ("Naibbe Bif", (0.06, -0.04)),
        "Cipher_BifSyllabic_Dante": ("Bif-Syllabic", (-0.06, 0.14)),
        "Timm_Bifolio_HiCopy": ("Timm HiCopy", (-0.18, 0.09)),
        "Timm_Bifolio_LowCopy": ("Timm LowCopy", (0.04, 0.04)),
        "Rugg_2D_Bifolio_LinePos": ("Rugg 2D Bif", (0.06, -0.04)),
        "Latin_CaesarApicius": ("Latin", (-0.11, 0.09)),
        "Latin_Cappelli_BifDrift": ("Cappelli", (-0.15, 0.09)),
    }
    for r in rows:
        if r["name"] in lbl_b:
            tx, (dx, dy) = lbl_b[r["name"]]
            ax.annotate(tx, (r["wc_given_sub"], r["sub_given_wc"]), xytext=(r["wc_given_sub"] + dx, r["sub_given_wc"] + dy), fontsize=7.2, arrowprops=dict(arrowstyle="-", lw=0.4, color="#555"))
    ax.set_xlabel("Conditional Word-Cache Gain W|Sub (BPT)")
    ax.set_ylabel("Conditional Subword-Drift Gain Sub|W (BPT)")
    ax.set_title("B. Exact Kraft=1 Causal LOQO Adaptation Plane")
    ax.grid(alpha=0.25)

    # 1C: Macro Stars_B Pareto (I_ex vs KW>=50%) + Zero-Wrap Timm 2020
    ax = axes[1, 0]
    for r in rows:
        if r["name"] == "Voynich_CurrierA": continue
        c, m, sz = cat_color(r["name"])
        ax.scatter(r["stars_I_ex"], r["stars_kw50"] * 100, c=c, marker=m, s=sz, edgecolors="k", linewidths=0.5, zorder=4)
    # Add Zero-Wrap Published Timm 2020!
    zt = next(r for r in zw if r["name"] == "ZW_Timm_Published_2020")
    ax.scatter(zt["stars_I_ex"], zt["stars_kw50"] * 100, c="#bf360c", marker="*", s=140, edgecolors="k", linewidths=0.6, zorder=5)
    ax.annotate("Timm Pub 2020 (Zero-Wrap)", (zt["stars_I_ex"], zt["stars_kw50"] * 100), xytext=(zt["stars_I_ex"] - 0.16, zt["stars_kw50"] * 100 + 3.5), fontsize=7.3, fontweight="bold", arrowprops=dict(arrowstyle="->", lw=0.6))
    for nm, tx, dx, dy in [
        ("Voynich_ZL3b_All", "ZL3b", 0.03, -4.5),
        ("Naibbe_Pliny_Pub", "Naibbe Pliny", 0.04, -2.5),
        ("Naibbe_Dante_BifolioKey", "Naibbe Bif", 0.03, 4.5),
        ("Naibbe_Dante_Bif_LinePos", "Naibbe Bif+LP", -0.11, 4.5),
        ("Timm_Bifolio_LowCopy", "Timm Bif Low", 0.03, 2.5),
        ("Timm_Bifolio_HiCopy", "Timm Bif Hi", -0.11, -4.5),
        ("Rugg_2D_Bifolio_LinePos", "Rugg 2D Bif", -0.09, -6.5),
    ]:
        rr = next(x for x in rows if x["name"] == nm)
        ax.annotate(tx, (rr["stars_I_ex"], rr["stars_kw50"] * 100), xytext=(rr["stars_I_ex"] + dx, rr["stars_kw50"] * 100 + dy), fontsize=7.2, arrowprops=dict(arrowstyle="-", lw=0.4, color="#555"))
    ax.set_xlabel("Stars_B Folio Excess MI I_excess (bits)")
    ax.set_ylabel("Single-Folio Concentrated Keywords KW>=50% (%)")
    ax.set_title("C. Macro Folio Specificity vs Keyword Over-Concentration")
    ax.grid(alpha=0.25)

    # 1D: Standardized Pareto L2 Error Bar Chart (sorted)
    ax = axes[1, 1]
    show = [r for r in rows if r["name"] not in ("Voynich_CurrierA", "Voynich_CurrierB")]
    show.sort(key=lambda r: r["pareto_l2"])
    names = [r["name"].replace("_", " ") for r in show]
    vals = [r["pareto_l2"] for r in show]
    cols = [cat_color(r["name"])[0] for r in show]
    y_pos = np.arange(len(show))
    bars = ax.barh(y_pos, vals, color=cols, alpha=0.85, edgecolor="k", linewidth=0.4)
    ax.set_yticks(y_pos); ax.set_yticklabels(names, fontsize=7.0)
    ax.invert_yaxis()
    for b, r in zip(bars, show):
        ax.text(b.get_width() + 0.05, b.get_y() + b.get_height() / 2, f"{r['pareto_l2']:.2f} ({r['n_gates_pass']}/8)", va="center", fontsize=6.7)
    ax.set_xlim(0, max(vals) * 1.28)
    ax.set_xlabel("Standardized 11-Axis Pareto L2 Error vs ZL3b (lower = closer)")
    ax.set_title("D. Historical Mechanisms Quantitative Pareto Ranking")
    ax.grid(axis="x", alpha=0.25)

    fig.suptitle("Exp 1: Historical Generative Mechanisms Pareto Audit (Real Greshko 2025 Naibbe, Timm 2020, Rugg 2D & Ciphers)", fontsize=10.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(out_dir, "fig1_historical_mechanisms_pareto.png"), dpi=150)
    plt.close(fig)

    # --- FIG 2: Cross-Section Multi-Scribe Visual Paleography ---
    e2 = summary["exp2"]
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.1), dpi=150)

    # 2A: 5-Scribe Visual LOQO
    ax = axes[0]
    feats = ["hand", "ink", "pitch", "geom", "parch", "illus"]
    flbls = ["V_hand\n(All Ink)", "V_ink\n(Batch)", "V_pitch\n(Layout)", "V_geom\n(Motor)", "V_parch\n(Null)", "V_illus\n(Null)"]
    mf1s = [e2["exp2a_5scribe_loqo"][f]["macro_f1"] for f in feats]
    n_mf1s = [e2["exp2a_5scribe_loqo"][f]["null_f1_mean"] for f in feats]
    x = np.arange(len(feats))
    ax.bar(x - 0.18, mf1s, 0.35, label="LOQO Macro-F1", color=["#1565c0","#1976d2","#2196f3","#42a5f5","#9e9e9e","#bdbdbd"], edgecolor="k", lw=0.5)
    ax.bar(x + 0.18, n_mf1s, 0.35, label="30x Perm Null", color="#eceff1", edgecolor="#555", lw=0.5, hatch="//")
    for i, v in enumerate(mf1s):
        ax.text(i - 0.18, v + 0.012, f"{v:.2f}", ha="center", fontsize=7.0)
    ax.set_xticks(x); ax.set_xticklabels(flbls, fontsize=7.2)
    ax.set_ylim(0, 0.55); ax.set_ylabel("Macro-F1 (5 Scribes, 17 Quires)")
    ax.set_title("A. 5-Scribe Visual LOQO (180 Canvases)")
    ax.legend(loc="upper right"); ax.grid(axis="y", alpha=0.25)

    # 2B: Zero-Shot Herbal (H1 vs H2) -> Non-Herbal
    ax = axes[1]
    t_grps = ["Balneo_H2_P2", "Stars_H3_P2", "f58_H3_P2", "Pharma_H1_P2", "AstroZod_H4_P2"]
    t_lbls = ["Balneo\n(H2)", "Stars\n(H3)", "f58r/v\n(H3)", "Pharma\n(H1)", "Astro/Zod\n(H4, n=8)"]
    x = np.arange(len(t_grps))
    for off, fn, col in [(-0.27, "hand", "#1565c0"), (-0.09, "pitch", "#2e7d32"), (0.09, "ink", "#6a1b9a"), (0.27, "geom", "#ef6c00")]:
        auc_val = e2["exp2b1_herbal_to_nonherbal"][fn]["Balneo_vs_Pharma_AUC"]
        vals = [e2["exp2b1_herbal_to_nonherbal"][fn][g] for g in t_grps]
        ax.bar(x + off, vals, 0.17, label=f"V_{fn} (AUC={auc_val:.2f})", color=col, alpha=0.88, edgecolor="k", lw=0.4)
    ax.axhline(0.5, color="#c62828", ls="--", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(t_lbls, fontsize=7.2)
    ax.set_ylim(0, 1.18); ax.set_ylabel("Zero-Shot Predicted P(Hand 2 / B-type)")
    ax.set_title("B. Zero-Shot Herbal (H1 vs H2) -> Unseen Sections")
    ax.legend(loc="upper right", fontsize=6.5, ncol=2); ax.grid(axis="y", alpha=0.25)

    # 2C: Currier-B-Only Hand 2 vs Hand 3 (Exposing Confound)
    ax = axes[2]
    f2c = ["geom", "pitch", "ink", "hand", "parch", "illus"]
    l2c = ["V_geom\n(Motor)", "V_pitch\n(Layout)", "V_ink\n(Batch)", "V_hand\n(All)", "V_parch\n(TRAP!)", "V_illus\n(TRAP!)"]
    aucs = [e2["exp2b2_currierB_H2_vs_H3"][f]["AUC_Herbal_H2_vs_H3"] for f in f2c]
    cols = ["#ef6c00", "#2e7d32", "#1976d2", "#1565c0", "#c62828", "#b71c1c"]
    bars = ax.bar(np.arange(len(f2c)), aucs, color=cols, alpha=0.88, edgecolor="k", lw=0.5)
    ax.axhline(0.5, color="#444", ls="--", lw=0.8, label="Random (0.50)")
    for b, v in zip(bars, aucs):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.02, f"{v:.2f}", ha="center", fontsize=7.3, fontweight="bold")
    ax.set_xticks(np.arange(len(f2c))); ax.set_xticklabels(l2c, fontsize=7.2)
    ax.set_ylim(0, 1.02); ax.set_ylabel("Zero-Shot Herbal H2 vs Non-T H3 AUC")
    ax.set_title("C. Currier-B H2 vs H3: Motor Fail vs Parchment Trap")
    ax.grid(axis="y", alpha=0.25)

    fig.suptitle("Exp 2: Cross-Section Multi-Scribe Visual Paleography on 181 Yale Beinecke MS 408 IIIF Scans (500 px)", fontsize=10.2, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(out_dir, "fig2_cross_section_paleography.png"), dpi=150)
    plt.close(fig)

    # --- FIG 3: Physical Bifolio Coupling & Glyph-Inventory HOG Leakage Trap ---
    e3 = summary["exp3"]
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=150)
    blks = ["Herbal_A_H1", "Balneo_B_H2", "Stars_B_H3"]
    blbls = ["Herbal A\n(Scribe 1, n=91)", "Balneo B\n(Scribe 2, n=20)", "Stars B\n(Scribe 3, n=22)"]
    f_order = [("V_ink", "Ink Batch", "#1565c0"), ("V_hog_raw", "Raw HOG", "#c62828"), ("V_hog_oof_res", "OOF-Res HOG", "#2e7d32"), ("V_parch", "Blank Parchment", "#9e9e9e")]
    x = np.arange(len(blks))

    # 3A: Conjoint Bifolio > Non-Conjoint Diff
    ax = axes[0]
    w = 0.19
    for idx, (fk, fl, col) in enumerate(f_order):
        vals = [next(r["bif_diff"] for r in e3 if r["block"] == b and r["feature"] == fk) for b in blks]
        ps = [next(r["bif_perm_p"] for r in e3 if r["block"] == b and r["feature"] == fk) for b in blks]
        bars = ax.bar(x + (idx - 1.5) * w, vals, w, label=fl, color=col, alpha=0.88, edgecolor="k", lw=0.4)
        for b, v, p in zip(bars, vals, ps):
            star = "**" if p < 0.01 else ("*" if p <= 0.05 else "")
            if star:
                ax.text(b.get_x() + b.get_width() / 2, v + (0.012 if v >= 0 else -0.028), star, ha="center", fontsize=8.5, fontweight="bold")
    ax.axhline(0, color="#333", lw=0.7)
    ax.set_xticks(x); ax.set_xticklabels(blbls)
    ax.set_ylim(-0.24, 0.42)
    ax.set_ylabel("Conjoint Bifolio - Non-Conjoint Cosine Sim")
    ax.set_title("A. Physical Bifolio Sheet Clustering (1,000-Perm)")
    ax.legend(loc="lower left", fontsize=7.2); ax.grid(axis="y", alpha=0.25)

    # 3B: Within-Quire Mantel rho (Raw HOG vs OOF-Res HOG vs Ink vs Parch)
    ax = axes[1]
    for idx, (fk, fl, col) in enumerate(f_order):
        vals = [next(r["mantel_sameQ_rho"] for r in e3 if r["block"] == b and r["feature"] == fk) for b in blks]
        ps = [next(r["mantel_perm_p"] for r in e3 if r["block"] == b and r["feature"] == fk) for b in blks]
        bars = ax.bar(x + (idx - 1.5) * w, vals, w, label=fl, color=col, alpha=0.88, edgecolor="k", lw=0.4)
        for b, v, p in zip(bars, vals, ps):
            star = "**" if p < 0.01 else ("*" if p <= 0.05 else "")
            if star:
                ax.text(b.get_x() + b.get_width() / 2, v + 0.012, star, ha="center", fontsize=8.5, fontweight="bold")
    ax.axhline(0, color="#333", lw=0.7)
    ax.set_xticks(x); ax.set_xticklabels(blbls)
    ax.set_ylabel("Within-Quire Mantel rho with Text Char2")
    ax.set_title("B. Glyph-Inventory HOG Leakage Trap (Raw -> OOF-Res Collapse)")
    ax.legend(loc="upper left", fontsize=7.2); ax.grid(axis="y", alpha=0.25)

    fig.suptitle("Exp 3: Physical Bifolio Writing Proof vs Glyph-Inventory HOG Leakage Trap (3 Single-Scribe Blocks)", fontsize=10.2, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(out_dir, "fig3_bifolio_physical_and_hog_trap.png"), dpi=150)
    plt.close(fig)

    # --- FIG 4: 900px Quire T Stars & Quire M Balneo ---
    e4t = summary["exp4"]["quire_T"]
    e4m = summary["exp4"]["quire_M"]
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.1), dpi=150)

    # 4A: Quire T 193 y-Aligned Paragraphs (Red vs Plain Star)
    ax = axes[0]
    pt = [t for t in e4t["paragraph_tests"] if t["metric"] not in ("ParaLen_tok", "ParaLen_lines")]
    mlbls = [t["metric"].replace("_rate", "") for t in pt]
    rvals = [t["red_mean"] for t in pt]; pvals = [t["plain_mean"] for t in pt]
    y = np.arange(len(pt))
    ax.barh(y - 0.18, rvals, 0.35, label=f"Red-Filled Star (n={e4t['n_red_aligned']})", color="#c62828", alpha=0.88, edgecolor="k", lw=0.4)
    ax.barh(y + 0.18, pvals, 0.35, label=f"Plain/Open Star (n={e4t['n_plain_aligned']})", color="#90a4ae", alpha=0.88, edgecolor="k", lw=0.4)
    ax.set_yticks(y); ax.set_yticklabels(mlbls, fontsize=7.4); ax.invert_yaxis()
    ax.set_xlabel("Mean Rate Across Paragraphs (all MW p > 0.11)")
    ax.set_title("A. Quire T: 193 Star-Paragraphs (0/10 Diff)")
    ax.legend(loc="lower right", fontsize=7.0); ax.grid(axis="x", alpha=0.25)

    # 4B: Decorative Alternation & B=6 Orphan-Star Surge
    ax = axes[1]
    cats = ["Adj. Same-Color\n(Obs vs Null)", "Orphan Stars\n(B=6 vs B=1..5)"]
    v1 = [e4t["adj_same_frac"] * 100, e4t["b6_orphan_frac"] * 100]
    v2 = [e4t["adj_exp_frac"] * 100, e4t["b15_orphan_frac"] * 100]
    x = np.arange(2)
    b1 = ax.bar(x - 0.18, v1, 0.34, color=["#c62828", "#6a1b9a"], alpha=0.88, edgecolor="k", lw=0.5, label="Observed / Inner B=6")
    b2 = ax.bar(x + 0.18, v2, 0.34, color=["#cfd8dc", "#b0bec5"], alpha=0.95, edgecolor="k", lw=0.5, hatch="//", label="Random Null / Outer B=1..5")
    ax.text(0 - 0.18, v1[0] + 1.5, f"{v1[0]:.1f}%", ha="center", fontsize=7.5, fontweight="bold")
    ax.text(0 + 0.18, v2[0] + 1.5, f"{v2[0]:.1f}%", ha="center", fontsize=7.5)
    ax.text(0, 62, f"z = {e4t['adj_alt_z']:+.2f}\np = {e4t['adj_alt_p']:.1e}", ha="center", fontsize=7.4, bbox=dict(boxstyle="round,pad=0.2", fc="#ffebee", ec="#c62828", lw=0.5))
    ax.text(1 - 0.18, v1[1] + 1.5, f"{v1[1]:.1f}%", ha="center", fontsize=7.5, fontweight="bold")
    ax.text(1 + 0.18, v2[1] + 1.5, f"{v2[1]:.1f}%", ha="center", fontsize=7.5)
    ax.text(1, 62, f"Fisher\np = {e4t['b6_vs_b15_fisher_p']:.1e}", ha="center", fontsize=7.4, bbox=dict(boxstyle="round,pad=0.2", fc="#f3e5f5", ec="#6a1b9a", lw=0.5))
    ax.set_xticks(x); ax.set_xticklabels(cats, fontsize=7.8)
    ax.set_ylim(0, 74); ax.set_ylabel("Percentage (%)")
    ax.set_title("B. Quire T Rubrication Rhythm & B=6 Decoupling")
    ax.grid(axis="y", alpha=0.25)

    # 4C: Quire M Balneo Green vs Blue Pool Fractions by Folio/Bifolio
    ax = axes[2]
    mfols = e4m["per_folio"]
    x = np.arange(len(mfols))
    gs = [r["green_frac"] * 100 for r in mfols]
    bs = [r["blue_frac"] * 100 for r in mfols]
    ax.bar(x, gs, 0.72, color="#2e7d32", alpha=0.88, label="Green Pool %", edgecolor="k", lw=0.3)
    ax.bar(x, bs, 0.72, bottom=gs, color="#1565c0", alpha=0.88, label="Blue Pool %", edgecolor="k", lw=0.3)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r['folio'][1:]}\n(B{r['bifolio']})" for r in mfols], fontsize=5.8, rotation=0)
    ax.set_ylim(0, 5.8)
    ax.set_ylabel("Water Pigment Area (% of page)")
    ax.set_title(f"C. Quire M Balneo Pools (Mantel p={e4m['mantel_paint_char2_p']:.2f}, Bif p={e4m['bif_gb_mw_p']:.2f})")
    ax.legend(loc="upper left", fontsize=7.0); ax.grid(axis="y", alpha=0.25)

    fig.suptitle("Exp 4: 900 px Non-Herbal Multimodal Audit — Quire T Marginal Stars (n=23) & Quire M Balneo Pools (n=19)", fontsize=10.2, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(out_dir, "fig4_quireT_stars_and_quireM_balneo.png"), dpi=150)
    plt.close(fig)


def write_csvs(summary, out_dir):
    # CSV 1: Exp 1
    rows1 = summary["exp1"]["full_16q"] + summary["exp1"]["zero_wrap_starsB"]
    f1 = ["name","n_tok","n_types","mean_len","H2","c3_bpt","c4_bpt","c5_bpt","slot_bpt","c3_lt_slot","c5_lt_c4","d34","dH_word","jsd_init","jsd_fin","int_ex_z","int_ed1_z","xl_ed1_ratio","sub_given_wc","wc_given_sub","sub_pos_g","stars_I_ex","stars_kw50","stars_r50","stars_CF_c2","n_gates_pass","pareto_l2","failed_gates","kraft_err"]
    with open(os.path.join(out_dir, "exp1_historical_mechanisms_pareto.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=f1, extrasaction="ignore")
        w.writeheader()
        for r in rows1: w.writerow(r)

    # CSV 2: Exp 2
    rows2 = []
    for k, d in summary["exp2"]["exp2a_5scribe_loqo"].items():
        rows2.append({"subexp": "2A_5Scribe_LOQO", "feature": k, **d})
    for k, d in summary["exp2"]["exp2b1_herbal_to_nonherbal"].items():
        rows2.append({"subexp": "2B1_Herbal_to_NonHerbal", "feature": k, **d})
    for k, d in summary["exp2"]["exp2b2_currierB_H2_vs_H3"].items():
        rows2.append({"subexp": "2B2_BalneoH2_vs_StarsH3_to_Herbal", "feature": k, **d})
    cols2 = sorted({k for r in rows2 for k in r})
    with open(os.path.join(out_dir, "exp2_cross_section_paleography.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols2)
        w.writeheader()
        for r in rows2: w.writerow(r)

    # CSV 3: Exp 3
    cols3 = ["block","n_fol","feature","bif_diff","bif_perm_p","mantel_sameQ_rho","mantel_perm_p","nonconj_rho","oof_3pc_r2"]
    with open(os.path.join(out_dir, "exp3_physical_bifolio_hog_leakage.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols3)
        w.writeheader()
        for r in summary["exp3"]: w.writerow(r)

    # CSV 4: Exp 4
    rows4 = []
    for t in summary["exp4"]["quire_T"]["paragraph_tests"]:
        rows4.append({"section": "QuireT_StarPara", **t})
    with open(os.path.join(out_dir, "exp4_nonherbal_900px_stars_balneo.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["section","metric","red_mean","plain_mean","mw_p","core_dA_rho","core_dA_p"])
        w.writeheader()
        for r in rows4: w.writerow(r)


def verify_fast(data_dir):
    print("Running fast self-verification (Kraft=1, Naibbe tables, 500px/900px sanity)...")
    gm, ug = load_naibbe_tables(os.path.join(data_dir, "naibbe_tables.csv"))
    assert len(gm) >= 400 and len(ug) >= 100, f"Unexpected Naibbe table size: {len(gm)}"
    _, zl_lines = parse_ivtff(os.path.join(data_dir, "ZL3b-n.txt"))
    zl_para = [r for r in zl_lines if r["is_para"] and r["quire"] != "?"]
    sub = [r for r in zl_para if r["quire"] in ("A", "B", "M", "T")]
    res = evaluate_corpus("FastCheck_4Q", sub, group_key="quire", eval_stars_macro=False)
    assert res["kraft_err"] < 1e-12, f"Kraft check failed: {res['kraft_err']}"
    assert res["sub_given_wc"] > res["wc_given_sub"], "Expected Sub|W > W|Sub on Voynich"
    v_test = extract_clean_500(os.path.join(data_dir, "iiif_500", "f103r.jpg"))
    assert v_test is not None and len(v_test["hand"]) == 34
    print(f"PASS! Naibbe entries={len(gm)}, Kraft_err={res['kraft_err']:.2e}, Sub|W={res['sub_given_wc']:+.4f} > W|Sub={res['wc_given_sub']:+.4f}, 500px hand dim={len(v_test['hand'])}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/out_b1")
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--verify-fast", action="store_true")
    ap.add_argument("--replot-from-json", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    if args.replot_from_json:
        summary = json.load(open(os.path.join(args.out_dir, "results_b1_summary.json"), encoding="utf-8"))
        make_all_figures(summary, args.out_dir)
        print("Replotted all 4 figures cleanly.")
        return

    manifest = fetch_all_sources(args.data_dir)
    if args.fetch:
        print(f"Fetched & verified all sources ({manifest['total_bytes']/1e6:.2f} MB).")
        return
    if args.verify_fast:
        verify_fast(args.data_dir)
        return

    t0 = time.time()
    exp1 = run_exp1(args.data_dir)
    meta, fol_toks = build_folio_meta_and_toks(os.path.join(args.data_dir, "ZL3b-n.txt"))
    vis500 = {}
    img_dir = os.path.join(args.data_dir, "iiif_500")
    for fn in sorted(os.listdir(img_dir)):
        if fn.endswith(".jpg"):
            d = extract_clean_500(os.path.join(img_dir, fn))
            if d is not None:
                vis500[fn[:-4]] = d
    print(f"\nExtracted clean Gaussian 500px features for {len(vis500)} canvases.")
    exp2 = run_exp2_paleography(meta, vis500)
    exp3 = run_exp3_physical_bifolio_hog_trap(meta, fol_toks, vis500)
    exp4 = run_exp4_nonherbal_900px(args.data_dir)

    # Compact manifest (keep text SHA-256 + image collection digests + sample image SHA-256 so JSON stays < 35 KB)
    compact_manifest = {
        "total_bytes": manifest["total_bytes"],
        "texts": manifest["texts"],
        "iiif_500_summary": manifest["iiif_500_summary"],
        "iiif_900_summary": manifest["iiif_900_summary"],
        "iiif_sample_hashes": {
            "500_f1r": manifest["iiif_500"].get("f1r"),
            "500_f58r": manifest["iiif_500"].get("f58r"),
            "500_f67r": manifest["iiif_500"].get("f67r"),
            "900_f78r": manifest["iiif_900"].get("f78r"),
            "900_f103r": manifest["iiif_900"].get("f103r"),
            "900_f108v": manifest["iiif_900"].get("f108v"),
        },
    }
    summary = {
        "manifest": compact_manifest,
        "exp1": exp1,
        "exp2": exp2,
        "exp3": exp3,
        "exp4": exp4,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    with open(os.path.join(args.out_dir, "results_b1_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    write_csvs(summary, args.out_dir)
    make_all_figures(summary, args.out_dir)
    print(f"\nALL 4 EXPERIMENTS + CSVs + 4 FIGURES COMPLETED in {summary['elapsed_sec']}s -> {args.out_dir}")


if __name__ == "__main__":
    main()
