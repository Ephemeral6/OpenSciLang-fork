#!/usr/bin/env python3
"""
Six-Script Calibrated 2D Syntax Phase Diagram, Granularity Controls & Linear A/B Boundary Audit
===============================================================================================
Extends 20261231-035807-kdz88ht7ww-coder-111e by placing THREE deciphered/archaic Bronze Age
anchor corpora alongside the THREE undeciphered scripts on the exact same steelmanned
hierarchical Jelinek-Mercer fixed-slot + Bigram + Slot/Bigram mixture ruler with 30x dual
Monte Carlo negative controls:

  Undeciphered targets:
    1. Indus Valley Script (ICIT V=641, Canonical V=229, Dist V=128; Seals/Copper vs Pottery)
    2. Minoan Linear A (GORILA/Douros: word-level AND unsegmented whole-line granularity)
    3. Proto-Elamite (CDLI: non-numerical M-sign administrative lines)

  Deciphered / Archaic anchors:
    4. Mycenaean Linear B (DĀMOS / linearb.xyz: deciphered Greek syllabary; word-level,
       unsegmented whole-line granularity, AND exact sample-size + word-length matched
       position-resolved FIRST/MID/LAST comparison against Linear A)
    5. Proto-Cuneiform Uruk III (CDLI Public Domain: archaic sister proto-writing, QPC)
    6. Sumerian Ur III Cuneiform (CDLI Public Domain, 4 cities: Nippur, Umma, Girsu,
       Puzrish-Dagan/Drehem):
         - Cylinder Seals (@seal) at SIGN level (morpho-syllabic/logographic formulas)
         - Cylinder Seals (@seal) at WORD level (slot-heavy personal-name/title formulas)
         - Administrative Tablet Lines at SIGN level (same script/language/cities, isolating
           the pure seal-genre shift vector on the 2D phase diagram)

Also computes bootstrap 95% confidence intervals for directional asymmetry (Backward - Forward)
across all 6 scripts to test whether Indus's right-anchored asymmetry is unique.

Usage:
  python six_script_calibrated_phase_diagram.py --datadir .local-data --outdir .
  python six_script_calibrated_phase_diagram.py --download --outdir .
"""

import argparse
import collections
import csv
import hashlib
import json
import math
import os
import random
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


URLS = {
    "indus_inscriptions.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/inscriptions.csv",
    "indus_xlits.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/xlits.csv",
    "LinearAInscriptions.js": "https://raw.githubusercontent.com/mwenge/lineara.xyz/master/LinearAInscriptions.js",
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "proto_elamite.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000",
    "uruk3_qpc.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Uruk+III+%28ca.+3200-3000+BC%29&format=atf&aspect=inscriptions&limit=3000",
    "ur3_umma.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&f%5Bprovenience%5D%5B0%5D=Umma+%28mod.+Tell+Jokha%29&format=atf&aspect=inscriptions&limit=2500",
    "ur3_girsu.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&f%5Bprovenience%5D%5B0%5D=Girsu+%28mod.+Tello%29&format=atf&aspect=inscriptions&limit=2500",
    "ur3_drehem.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&f%5Bprovenience%5D%5B0%5D=Puzri%C5%A1-Dagan+%28mod.+Drehem%29&format=atf&aspect=inscriptions&limit=2500",
    "ur3_nippur.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&f%5Bprovenience%5D%5B0%5D=Nippur+%28mod.+Nuffar%29&format=atf&aspect=inscriptions&limit=2500",
}


# ---------------------------------------------------------------------------
# Exact steelmanned hierarchical Jelinek-Mercer ruler (verbatim from Round 3)
# ---------------------------------------------------------------------------
def eval_steelman_jm(train_seqs, test_seqs, vocab_set, direction="forward", return_per_seq=False):
    V_eff = len(vocab_set)
    prep = lambda seqs: [tuple(reversed(s)) if direction == "backward" else s for s in seqs]
    tr_all = prep(train_seqs)
    te_all = prep(test_seqs)

    tr_sub = [s for idx, s in enumerate(tr_all) if idx % 5 != 0]
    va_sub = [s for idx, s in enumerate(tr_all) if idx % 5 == 0]
    if len(va_sub) < 10:
        tr_sub, va_sub = tr_all, tr_all

    def count_all(seqs):
        uni = collections.Counter()
        tot = 0
        bi = collections.defaultdict(collections.Counter)
        bi_tot = collections.Counter()
        s3 = collections.defaultdict(collections.Counter)
        s3_tot = collections.Counter()
        s5 = collections.defaultdict(collections.Counter)
        s5_tot = collections.Counter()
        se = collections.defaultdict(collections.Counter)
        se_tot = collections.Counter()
        for seq in seqs:
            L = len(seq)
            for i, s in enumerate(seq):
                uni[s] += 1
                tot += 1
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                bi[p1][s] += 1
                bi_tot[p1] += 1
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else
                      ("LAST" if i == L - 1 else
                       ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
                ke = (i, min(L, 8))
                s3[k3][s] += 1; s3_tot[k3] += 1
                s5[k5][s] += 1; s5_tot[k5] += 1
                se[ke][s] += 1; se_tot[ke] += 1
        return uni, tot, bi, bi_tot, s3, s3_tot, s5, s5_tot, se, se_tot

    def eval_slot_only(cnts, seqs, a_u, we, w5, w3):
        uni, tot, _, _, s3, s3t, s5, s5t, se, setot = cnts
        wu = 1.0 - we - w5 - w3
        ce = 0.0; n = 0
        for seq in seqs:
            L = len(seq)
            for i, s in enumerate(seq):
                pu = (uni[s] + a_u) / (tot + a_u * V_eff)
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else
                      ("LAST" if i == L - 1 else
                       ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
                ke = (i, min(L, 8))
                p3 = s3[k3][s] / s3t[k3] if s3t[k3] else pu
                p5 = s5[k5][s] / s5t[k5] if s5t[k5] else p3
                pe = se[ke][s] / setot[ke] if setot[ke] else p5
                ps = we * pe + w5 * p5 + w3 * p3 + wu * pu
                ce += -math.log2(ps); n += 1
        return ce / max(1, n)

    def eval_full(cnts, seqs, a_u, slot_w, wb, wm, collect_seq=False):
        uni, tot, bi, bit, s3, s3t, s5, s5t, se, setot = cnts
        we, w5, w3 = slot_w
        wu = 1.0 - we - w5 - w3
        ce = collections.defaultdict(float)
        ce1 = collections.defaultdict(float)
        pos_uni = collections.defaultdict(float)
        pos_slot = collections.defaultdict(float)
        pos_n = collections.Counter()
        seq_bi_gain = []
        seq_ms_gain = []
        seq_lens = []
        n = n1 = 0
        for seq in seqs:
            L = len(seq)
            sb_u = sb_b = sb_s = sb_m = 0.0
            for i, s in enumerate(seq):
                pu = (uni[s] + a_u) / (tot + a_u * V_eff)
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else
                      ("LAST" if i == L - 1 else
                       ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
                ke = (i, min(L, 8))
                p3 = s3[k3][s] / s3t[k3] if s3t[k3] else pu
                p5 = s5[k5][s] / s5t[k5] if s5t[k5] else p3
                pe = se[ke][s] / setot[ke] if setot[ke] else p5
                ps = we * pe + w5 * p5 + w3 * p3 + wu * pu
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                pb_mle = bi[p1][s] / bit[p1] if bit[p1] else pu
                pb = wb * pb_mle + (1.0 - wb) * pu
                pm = wm * pb + (1.0 - wm) * ps
                lu, ls, lb, lm = -math.log2(pu), -math.log2(ps), -math.log2(pb), -math.log2(pm)
                ce["uni"] += lu; ce["slot"] += ls; ce["bi"] += lb; ce["mix"] += lm
                pos_uni[k3] += lu; pos_slot[k3] += ls; pos_n[k3] += 1
                sb_u += lu; sb_b += lb; sb_s += ls; sb_m += lm
                if i >= 1:
                    ce1["uni"] += lu; ce1["slot"] += ls; ce1["bi"] += lb; ce1["mix"] += lm
                    n1 += 1
                n += 1
            if collect_seq:
                seq_bi_gain.append(sb_u - sb_b)
                seq_ms_gain.append(sb_s - sb_m)
                seq_lens.append(L)
        out = {
            "n_train": len(tr_all), "n_test": len(te_all), "n_tokens": n,
            "mean_len_test": round(n / max(1, len(te_all)), 2),
            "vocab_size": V_eff,
            "H_uni": round(ce["uni"] / max(1, n), 4),
            "H_slot": round(ce["slot"] / max(1, n), 4),
            "H_bi": round(ce["bi"] / max(1, n), 4),
            "H_mix": round(ce["mix"] / max(1, n), 4),
            "gain_slot": round((ce["uni"] - ce["slot"]) / max(1, n), 4),
            "gain_bi": round((ce["uni"] - ce["bi"]) / max(1, n), 4),
            "gain_mix_over_slot": round((ce["slot"] - ce["mix"]) / max(1, n), 4),
            "i1_gain_mix_over_slot": round((ce1["slot"] - ce1["mix"]) / max(1, n1), 4),
            "pos_slot_gain": {
                k: round((pos_uni[k] - pos_slot[k]) / max(1, pos_n[k]), 4)
                for k in ("FIRST", "MID", "LAST") if pos_n[k] > 0
            },
        }
        if collect_seq:
            out["_seq_bi"] = seq_bi_gain
            out["_seq_ms"] = seq_ms_gain
            out["_seq_L"] = seq_lens
        return out

    c_tr = count_all(tr_sub)
    best_a = min([0.1, 0.25, 0.5, 1.0], key=lambda a: eval_slot_only(c_tr, va_sub, a, 0.0, 0.0, 0.0))
    slot_grid = [
        (we, w5, w3)
        for we in [0.0, 0.2, 0.4, 0.6]
        for w5 in [0.0, 0.2, 0.4, 0.6]
        for w3 in [0.0, 0.2, 0.4, 0.6]
        if we + w5 + w3 <= 0.901
    ]
    best_sw = min(slot_grid, key=lambda w: eval_slot_only(c_tr, va_sub, best_a, *w))
    best_wb = min([0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85],
                  key=lambda wb: eval_full(c_tr, va_sub, best_a, best_sw, wb, 0.5)["H_bi"])
    best_wm = min([0.2, 0.4, 0.5, 0.6, 0.7, 0.8],
                  key=lambda wm: eval_full(c_tr, va_sub, best_a, best_sw, best_wb, wm)["H_mix"])
    c_full = count_all(tr_all)
    return eval_full(c_full, te_all, best_a, best_sw, best_wb, best_wm, collect_seq=return_per_seq)


def make_perm(seqs, rng):
    pool = [s for seq in seqs for s in seq]
    rng.shuffle(pool)
    out, idx = [], 0
    for seq in seqs:
        L = len(seq)
        out.append(tuple(pool[idx:idx + L]))
        idx += L
    return out


def make_slot_surr(seqs, rng):
    by_slot = collections.defaultdict(list)
    for seq in seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            by_slot[(i, L)].append(s)
    for k in by_slot:
        rng.shuffle(by_slot[k])
    ptrs = collections.Counter()
    out = []
    for seq in seqs:
        L = len(seq)
        row = []
        for i in range(L):
            k = (i, L)
            row.append(by_slot[k][ptrs[k]])
            ptrs[k] += 1
        out.append(tuple(row))
    return out


def run_controls(tr, te, vset, n_runs=30, seed=42):
    rng = random.Random(seed)
    p_bi, s_ms = [], []
    for _ in range(n_runs):
        p_bi.append(eval_steelman_jm(make_perm(tr, rng), make_perm(te, rng), vset)["gain_bi"])
        s_ms.append(eval_steelman_jm(make_slot_surr(tr, rng), make_slot_surr(te, rng), vset)["gain_mix_over_slot"])
    return {
        "n_runs": n_runs,
        "perm_bi_mean": round(float(np.mean(p_bi)), 4),
        "perm_bi_sd": round(float(np.std(p_bi)), 4),
        "slot_surr_ms_mean": round(float(np.mean(s_ms)), 4),
        "slot_surr_ms_sd": round(float(np.std(s_ms)), 4),
        "slot_surr_ms_max": round(float(max(s_ms)), 4),
    }


def eval_with_asymmetry(tr, te, vset, n_ctrl=30, seed=42):
    rf = eval_steelman_jm(tr, te, vset, "forward", return_per_seq=True)
    rb = eval_steelman_jm(tr, te, vset, "backward", return_per_seq=True)
    # Paired sequence-level bootstrap for (Bwd - Fwd) Bigram gain & Mix-Slot gain
    bi_f = np.array(rf.pop("_seq_bi")); bi_b = np.array(rb.pop("_seq_bi"))
    ms_f = np.array(rf.pop("_seq_ms")); ms_b = np.array(rb.pop("_seq_ms"))
    Ls = np.array(rf.pop("_seq_L")); rb.pop("_seq_L")
    rng = np.random.default_rng(seed)
    n = len(Ls)
    dbi_boot, dms_boot = [], []
    for _ in range(1000):
        idx = rng.integers(0, n, size=n)
        tot_l = Ls[idx].sum()
        dbi_boot.append((bi_b[idx].sum() - bi_f[idx].sum()) / tot_l)
        dms_boot.append((ms_b[idx].sum() - ms_f[idx].sum()) / tot_l)
    ctrl = run_controls(tr, te, vset, n_runs=n_ctrl, seed=seed)
    z_ms = round((rf["gain_mix_over_slot"] - ctrl["slot_surr_ms_mean"]) / max(1e-6, ctrl["slot_surr_ms_sd"]), 1)
    return {
        "forward": rf,
        "backward": rb,
        "controls": ctrl,
        "z_mix_over_slot": z_ms,
        "asym_bi_bwd_minus_fwd": round(rb["gain_bi"] - rf["gain_bi"], 4),
        "asym_bi_ci95": [round(float(np.percentile(dbi_boot, 2.5)), 4),
                         round(float(np.percentile(dbi_boot, 97.5)), 4)],
        "asym_ms_bwd_minus_fwd": round(rb["gain_mix_over_slot"] - rf["gain_mix_over_slot"], 4),
        "asym_ms_ci95": [round(float(np.percentile(dms_boot, 2.5)), 4),
                         round(float(np.percentile(dms_boot, 97.5)), 4)],
    }


def build_distributional_merge_map(train_seqs, full_vocab, target_v):
    freq = collections.Counter(s for seq in train_seqs for s in seq)
    top_ctx = [s for s, _ in freq.most_common(60)]
    ctx_idx = {s: i for i, s in enumerate(top_ctx)}
    D = 2 * len(top_ctx) + 4
    vecs = {s: np.zeros(D, dtype=np.float64) for s in full_vocab}
    for seq in train_seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            v = vecs[s]
            if i == 0: v[-4] += 1.0
            elif seq[i - 1] in ctx_idx: v[ctx_idx[seq[i - 1]]] += 1.0
            if i == L - 1: v[-3] += 1.0
            elif seq[i + 1] in ctx_idx: v[len(top_ctx) + ctx_idx[seq[i + 1]]] += 1.0
            if 0 < i < L - 1: v[-2] += 1.0
            v[-1] += 1.0
    sorted_signs = sorted(full_vocab, key=lambda s: (-freq[s], s))
    anchors = sorted_signs[:target_v]
    amat = np.vstack([vecs[a] for a in anchors])
    anorm = np.divide(amat, np.maximum(np.linalg.norm(amat, axis=1, keepdims=True), 1e-12))
    mp = {a: a for a in anchors}
    fallback = anchors[-1]
    for s in sorted_signs[target_v:]:
        v = vecs[s]
        nv = np.linalg.norm(v)
        mp[s] = fallback if nv < 1e-12 else anchors[int(np.argmax(anorm @ (v / nv)))]
    return mp


# ---------------------------------------------------------------------------
# Corpus loaders
# ---------------------------------------------------------------------------
def load_js_map(raw_bytes):
    raw = raw_bytes.decode("utf-8")
    s = raw[raw.index("var inscriptions = new Map(") + len("var inscriptions = new Map("):].lstrip()
    s = re.sub(r"\\U([0-9a-fA-F]{8})", lambda mo: chr(int(mo.group(1), 16)), s)
    s = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda mo: chr(int(mo.group(1), 16)), s)
    s = re.sub(r",\s*([\]\}])", r"\1", s)
    data, _ = json.JSONDecoder().raw_decode(s)
    return data


def load_indus(csv_bytes, xlits_bytes):
    rows = list(csv.DictReader(csv_bytes.decode("utf-8", errors="replace").splitlines()))
    corpus = []
    for r in rows:
        if r["complete"].strip() != "Y":
            continue
        signs = re.findall(r"\d{3}", r["text"].strip())
        if len(signs) < 2 or "000" in signs:
            continue
        corpus.append({
            "site": r["site"].strip() or "Unknown",
            "type": r["type"].strip(),
            "seq": tuple(reversed(signs)),
        })
    canon = {}
    for r in csv.DictReader(xlits_bytes.decode("utf-8", errors="replace").splitlines()):
        s = r["sign"].strip().zfill(3)
        c = r["canonical"].strip().zfill(3) if r["canonical"].strip() else s
        canon[s] = c
    return corpus, canon


def parse_linear_a(data):
    words_list, lines_list = [], []
    for _, obj in data:
        site = obj.get("site", "Unknown") or "Unknown"
        words = obj.get("words", [])
        cur, ok = [], True
        for w in words:
            if w in ("\n", "\r"):
                if ok and len(cur) >= 2:
                    lines_list.append((site, tuple(cur)))
                cur, ok = [], True
                continue
            if "\U0001076b" in w or any(c in w for c in "[]?"):
                ok = False
                continue
            sy = tuple(ch for ch in w if 0x10600 <= ord(ch) <= 0x1073F)
            if len(sy) >= 2:
                words_list.append((site, sy))
            if sy:
                cur.extend(sy)
        if ok and len(cur) >= 2:
            lines_list.append((site, tuple(cur)))
    return words_list, lines_list


def parse_linear_b(data):
    words_list, lines_list = [], []
    for _, obj in data:
        site = obj.get("site", "Unknown") or "Unknown"
        words = obj.get("words", [])
        cur, ok = [], True
        for idx, w in enumerate(words):
            if w in ("\n", "\r"):
                if ok and len(cur) >= 2:
                    lines_list.append((site, tuple(cur)))
                cur, ok = [], True
                continue
            pw = words[idx - 1] if idx > 0 else ""
            nw = words[idx + 1] if idx + 1 < len(words) else ""
            if w in ("[]?…") or pw in ("[", "]") or nw in ("[", "]") or any(c in w for c in "[]?…") or "\U0001076b" in w:
                ok = False
                continue
            sy = tuple(ch for ch in w if 0x10000 <= ord(ch) <= 0x1005D)
            if len(sy) >= 2:
                words_list.append((site, sy))
            if sy:
                cur.extend(sy)
        if ok and len(cur) >= 2:
            lines_list.append((site, tuple(cur)))
    return words_list, lines_list


def load_pe_msigns(atf_bytes):
    raw = atf_bytes.decode("utf-8", errors="replace")
    blocks = [b for b in re.split(r"(?=^&P\d+)", raw, flags=re.M) if b.strip().startswith("&P")]
    items = []
    for b in blocks:
        m = re.match(r"^&(P\d+)\s*=\s*(.*)$", b.splitlines()[0].strip())
        if not m:
            continue
        desig = m.group(2).strip()
        vol = "early" if desig.startswith(("MDP 06", "MDP 17")) else "late"
        for line in b.splitlines():
            lm = re.match(r"^(\d+[a-zA-Z]?)['\"]*\.\s*(.*)$", line.strip())
            if not lm:
                continue
            rest = lm.group(2)
            left = rest.rsplit(",", 1)[0] if "," in rest else rest
            if re.search(r"\bx\b|\[\.\.\.\]|\[", left):
                continue
            ms = [s.split("~")[0] for s in re.findall(r"(?:\|[A-Z0-9~_+()]+\||M\d+(?:~[a-z0-9]+)?)", left)]
            if len(ms) >= 2:
                items.append((vol, tuple(ms)))
    return items


def load_uruk3_qpc(atf_bytes):
    raw = atf_bytes.decode("utf-8", errors="replace")
    blocks = [b for b in re.split(r"(?=^&P\d+)", raw, flags=re.M) if b.strip().startswith("&P")]
    items = []
    for b in blocks:
        hdr = b.splitlines()[0]
        if ">>Q" in b or "Lexical" in hdr:
            continue
        m = re.match(r"^&(P\d+)", hdr)
        if not m:
            continue
        sp = int(hashlib.sha256(m.group(1).encode()).hexdigest()[:8], 16) % 2
        for ln in b.splitlines():
            lm = re.match(r"^\d+[a-zA-Z]?['\"]*\.\s*(.*)$", ln.strip())
            if not lm:
                continue
            rest = lm.group(1)
            right = rest.split(",", 1)[1] if "," in rest else rest
            if any(c in right for c in "[]?") or re.search(r"\bx\b|\.\.\.", right):
                continue
            signs = [s.rstrip("#!").split("~")[0] for s in right.split()
                     if not re.match(r"^\d+\(", s) and re.match(r"^[A-Z0-9|]", s)]
            if len(signs) >= 2:
                items.append((sp, tuple(signs)))
    return items


def tokenize_sumerian(text_lines, level="sign"):
    toks = []
    for ln in text_lines:
        ln = re.sub(r"^\d+[a-zA-Z]?['\"]*\.\s*", "", ln.strip())
        if any(c in ln for c in "[]?…") or re.search(r"\bx\b|\.\.\.", ln):
            return None
        ln = ln.replace("#", "").replace("!", "").replace("<", "").replace(">", "")
        for rw in ln.split():
            if re.match(r"^\d+\(", rw):
                continue
            if level == "word":
                toks.append(rw)
            else:
                rw2 = re.sub(r"(\{[^}]+\})", r"-\1-", rw)
                parts = [p for p in re.split(r"[-.]", rw2) if p and not re.match(r"^\d+\(", p)]
                toks.extend(parts)
    return tuple(toks) if len(toks) >= 2 else None


def parse_ur3_city(atf_bytes):
    raw = atf_bytes.decode("utf-8", errors="replace")
    blocks = [b for b in re.split(r"(?=^&P\d+)", raw, flags=re.M) if b.strip().startswith("&P")]
    seals_sign, seals_word, admin_sign = [], [], []
    for b in blocks:
        parts = re.split(r"(?=^@seal\b)", b, flags=re.M)
        for ln in parts[0].splitlines():
            ls = ln.strip()
            if re.match(r"^\d+[a-zA-Z]?['\"]*\.\s*", ls):
                seq = tokenize_sumerian([ls], "sign")
                if seq and 2 <= len(seq) <= 12:
                    admin_sign.append(seq)
        for p in parts[1:]:
            if any("$" in ln and "broken" in ln.lower() for ln in p.splitlines()):
                continue
            slines = [ln.strip() for ln in p.splitlines()[1:] if re.match(r"^\d+[a-zA-Z]?['\"]*\.\s*", ln.strip())]
            if not slines:
                continue
            ss = tokenize_sumerian(slines, "sign")
            if ss and 2 <= len(ss) <= 20:
                seals_sign.append(ss)
            sw = tokenize_sumerian(slines, "word")
            if sw and 2 <= len(sw) <= 20:
                seals_word.append(sw)
    return seals_sign, seals_word, admin_sign


def dedup_unseen(tr_raw, te_raw):
    tr = list(dict.fromkeys(tr_raw))
    trs = set(tr)
    te = [s for s in dict.fromkeys(te_raw) if s not in trs]
    vs = {c for seq in tr + te for c in seq}
    return tr, te, vs


def matched_subsample(tr, te, vs, n_tr=343, n_te=301, n_rep=20, seed=500):
    rng = random.Random(seed)
    sl, bi, ms = [], [], []
    for _ in range(n_rep):
        tr_s = tr if len(tr) <= n_tr else rng.sample(tr, n_tr)
        te_s = te if len(te) <= n_te else rng.sample(te, n_te)
        r = eval_steelman_jm(tr_s, te_s, vs, "forward")
        sl.append(r["gain_slot"]); bi.append(r["gain_bi"]); ms.append(r["gain_mix_over_slot"])
    return {
        "n_train": min(n_tr, len(tr)), "n_test": min(n_te, len(te)), "n_rep": n_rep,
        "slot_mean": round(float(np.mean(sl)), 4), "slot_sd": round(float(np.std(sl)), 4),
        "bi_mean": round(float(np.mean(bi)), 4), "bi_sd": round(float(np.std(bi)), 4),
        "ms_mean": round(float(np.mean(ms)), 4), "ms_sd": round(float(np.std(ms)), 4),
    }


def make_figures(res: dict, outdir: str):
    plt.rcParams.update({"font.size": 9.6, "axes.titlesize": 10.6, "axes.labelsize": 9.6, "figure.dpi": 150})

    # Figure 1: 6-Script Calibrated 2D Syntax Phase Diagram + Directional Asymmetry
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.8))

    ax = axes[0]
    S = res["systems"]
    points = [
        # Undeciphered targets (solid markers)
        (S["LinearA_Words_HT->Other"]["forward"]["gain_slot"], S["LinearA_Words_HT->Other"]["forward"]["gain_mix_over_slot"],
         "Linear A Words\n(Undec., V=128)", "#1b7837", "s", -0.055, 0.25, True),
        (S["LinearA_Lines_HT->Other"]["forward"]["gain_slot"], S["LinearA_Lines_HT->Other"]["forward"]["gain_mix_over_slot"],
         "Linear A Lines\n(Unseg., L=4.2)", "#41ab5d", "s", 0.03, -0.10, True),
        (S["ProtoElamite_M_Full"]["forward"]["gain_slot"], S["ProtoElamite_M_Full"]["forward"]["gain_mix_over_slot"],
         "Proto-Elamite M\n(Undec., V=373)", "#e67e22", "^", 0.21, -0.10, True),
        (S["Indus_ICIT_641"]["forward"]["gain_slot"], S["Indus_ICIT_641"]["forward"]["gain_mix_over_slot"],
         "Indus Seals/Tabs\n(ICIT V=641)", "#0d3b66", "D", 0.43, 0.62, True),
        (S["Indus_Dist_128"]["forward"]["gain_slot"], S["Indus_Dist_128"]["forward"]["gain_mix_over_slot"],
         "Indus (V=128\nmatched)", "#2471a3", "D", 0.47, 0.34, True),
        (S["Indus_Pottery_Within"]["forward"]["gain_slot"], S["Indus_Pottery_Within"]["forward"]["gain_mix_over_slot"],
         "Indus Pottery", "#c0392b", "X", 0.13, 0.24, True),
        # Deciphered / Archaic anchors (hollow markers)
        (S["LinearB_Words_Py->Kn"]["forward"]["gain_slot"], S["LinearB_Words_Py->Kn"]["forward"]["gain_mix_over_slot"],
         "Linear B Words\n(Deciph. Greek)", "#006d2c", "P", 0.36, -0.06, False),
        (S["LinearB_Lines_Len2-8_Py->Kn"]["forward"]["gain_slot"], S["LinearB_Lines_Len2-8_Py->Kn"]["forward"]["gain_mix_over_slot"],
         "Linear B Lines\n(Unseg. L=5.3)", "#006d2c", "p", 0.01, 0.46, False),
        (S["UrukIII_QPC_Signs"]["forward"]["gain_slot"], S["UrukIII_QPC_Signs"]["forward"]["gain_mix_over_slot"],
         "Proto-Cuneiform\nUruk III (Archaic)", "#a63603", "v", -0.055, 0.62, False),
        (S["UrIII_Seals_SIGN_CrossCity"]["forward"]["gain_slot"], S["UrIII_Seals_SIGN_CrossCity"]["forward"]["gain_mix_over_slot"],
         "Ur III Seals [SIGN]\n(Other->Nippur)", "#6a1b9a", "*", -0.045, 1.54, False),
        (S["UrIII_Seals_SIGN_Nippur->Other"]["forward"]["gain_slot"], S["UrIII_Seals_SIGN_Nippur->Other"]["forward"]["gain_mix_over_slot"],
         "Ur III Seals [SIGN]\n(Nippur->Other)", "#4a148c", "*", 0.41, 1.48, False),
        (S["UrIII_Admin_SIGN_CrossCity"]["forward"]["gain_slot"], S["UrIII_Admin_SIGN_CrossCity"]["forward"]["gain_mix_over_slot"],
         "Ur III Admin [SIGN]\n(Same Script/Lang)", "#9c27b0", "h", -0.052, 0.95, False),
        (S["UrIII_Seals_WORD_CrossCity"]["forward"]["gain_slot"], S["UrIII_Seals_WORD_CrossCity"]["forward"]["gain_mix_over_slot"],
         "Ur III Seals [WORD]\n(L=4.2, Whole-Name)", "#8e24aa", "o", 0.37, 0.14, False),
    ]

    ax.axhspan(-0.14, 0.22, color="#edf8e9", alpha=0.38, zorder=0)
    ax.axhspan(0.86, 1.66, color="#f3e5f5", alpha=0.35, zorder=0)
    ax.axhline(0.0, color="#666666", linestyle=":", linewidth=0.8)
    ax.axvline(0.0, color="#666666", linestyle=":", linewidth=0.8)

    # Mechanistic shift vectors
    x1, y1 = S["LinearB_Words_Py->Kn"]["forward"]["gain_slot"], S["LinearB_Words_Py->Kn"]["forward"]["gain_mix_over_slot"]
    x2, y2 = S["LinearB_Lines_Len2-8_Py->Kn"]["forward"]["gain_slot"], S["LinearB_Lines_Len2-8_Py->Kn"]["forward"]["gain_mix_over_slot"]
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="->", color="#006d2c", lw=1.3, ls="--", alpha=0.75))
    xa, ya = S["UrIII_Admin_SIGN_CrossCity"]["forward"]["gain_slot"], S["UrIII_Admin_SIGN_CrossCity"]["forward"]["gain_mix_over_slot"]
    xs2, ys2 = S["UrIII_Seals_SIGN_Nippur->Other"]["forward"]["gain_slot"], S["UrIII_Seals_SIGN_Nippur->Other"]["forward"]["gain_mix_over_slot"]
    ax.annotate("", xy=(xs2, ys2), xytext=(xa, ya),
                arrowprops=dict(arrowstyle="->", color="#6a1b9a", lw=1.6, alpha=0.85))
    ax.text(0.32, 1.18, "Seal-Genre\nShift\n(+Slot, +MS)", fontsize=7.2, color="#6a1b9a", fontweight="bold", ha="center")
    xw, yw = S["UrIII_Seals_WORD_CrossCity"]["forward"]["gain_slot"], S["UrIII_Seals_WORD_CrossCity"]["forward"]["gain_mix_over_slot"]
    ax.plot([xw, xs2], [yw, ys2], color="#8e24aa", linestyle=":", linewidth=1.3, alpha=0.70)
    ax.text(0.31, 0.72, "Tokenization\nAxis (Word<->Sign)", fontsize=6.9, color="#8e24aa", style="italic", rotation=78, ha="center")

    for xv, yv, lbl, col, mk, tx, ty, solid in points:
        ms = 11.5 if mk == "*" else 7.8
        ax.plot(xv, yv, marker=mk, color=col, markersize=ms,
                markerfacecolor=col if solid else "white", markeredgewidth=1.7, zorder=5)
        ax.annotate(lbl, (xv, yv), xytext=(tx, ty), fontsize=7.1, color=col, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.75, alpha=0.75))

    ax.text(-0.055, 1.24, "Full Morpho-Logographic\nCuneiform Regime", fontsize=7.3, color="#4a148c", style="italic")
    ax.text(0.455, 0.79, "Indus Compact\nFormula Regime", fontsize=7.3, color="#0d3b66", style="italic", ha="center")
    ax.set_xlim(-0.068, 0.62)
    ax.set_ylim(-0.15, 1.68)
    ax.set_xlabel("Fixed-Slot Positional Gain (Uni - Slot, bits/sign)")
    ax.set_ylabel("Net Pairwise Syntax Beyond Slot (Slot - Mix, bits/sign)")
    ax.set_title("A. 6-Script Calibrated 2D Syntax Phase Diagram (Deciphered Anchors)")
    ax.grid(True, linestyle="--", alpha=0.28)

    # Panel B: Directional Asymmetry (Backward - Forward Bigram Gain, with 95% bootstrap CI)
    ax = axes[1]
    asym_order = [
        ("Indus_ICIT_641", "Indus (ICIT V=641)", "#0d3b66"),
        ("Indus_Canon_229", "Indus (Canon V=229)", "#2471a3"),
        ("Indus_Dist_128", "Indus (Dist V=128)", "#5499c7"),
        ("LinearA_Words_HT->Other", "Linear A (Words)", "#1b7837"),
        ("LinearA_Lines_HT->Other", "Linear A (Lines)", "#41ab5d"),
        ("ProtoElamite_M_Full", "Proto-Elamite (M)", "#e67e22"),
        ("UrukIII_QPC_Signs", "Uruk III (QPC)", "#a63603"),
        ("LinearB_Words_Py->Kn", "Linear B (Words, Py->Kn)", "#006d2c"),
        ("LinearB_Words_Kn->Py", "Linear B (Words, Kn->Py)", "#2ca25f"),
        ("UrIII_Seals_SIGN_CrossCity", "Ur III Seals [SIGN, ->Nip]", "#6a1b9a"),
        ("UrIII_Seals_SIGN_Nippur->Other", "Ur III Seals [SIGN, Nip->]", "#4a148c"),
        ("UrIII_Admin_SIGN_CrossCity", "Ur III Admin [SIGN, SOV]", "#ab47bc"),
    ]
    y = np.arange(len(asym_order))
    vals = [S[k]["asym_bi_bwd_minus_fwd"] for k, _, _ in asym_order]
    lo = [S[k]["asym_bi_bwd_minus_fwd"] - S[k]["asym_bi_ci95"][0] for k, _, _ in asym_order]
    hi = [S[k]["asym_bi_ci95"][1] - S[k]["asym_bi_bwd_minus_fwd"] for k, _, _ in asym_order]
    cols = [c for _, _, c in asym_order]
    ax.axvline(0.0, color="#333333", linewidth=1.0)
    ax.barh(y, vals, xerr=[lo, hi], color=cols, alpha=0.88, capsize=3, edgecolor="#222222", linewidth=0.5)
    for i, v in enumerate(vals):
        ha = "left" if v >= 0 else "right"
        xpos = v + (hi[i] + 0.008) if v >= 0 else v - (lo[i] + 0.008)
        ax.text(xpos, i, f"{v:+.3f}", va="center", ha=ha, fontsize=7.5,
                fontweight="bold" if abs(v) > 0.05 else "normal")
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for _, lbl, _ in asym_order], fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlim(-0.17, 0.185)
    ax.set_ylim(len(asym_order) - 0.1, -1.1)
    ax.text(-0.085, -0.68, "<-- Left-Anchored (Fwd > Bwd)", fontsize=7.4, color="#4a148c", ha="center", fontweight="bold")
    ax.text(0.09, -0.68, "Right-Anchored (Bwd > Fwd) -->", fontsize=7.4, color="#0d3b66", ha="center", fontweight="bold")
    ax.set_xlabel("Directional Asymmetry: Backward - Forward Bigram Gain (bits/sign, 95% CI)")
    ax.set_title("B. Directional Asymmetry: Indus Matches SOV Admin, Opposite Sumerian Seals")
    ax.grid(axis="x", linestyle="--", alpha=0.32)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig1_six_script_calibrated_phase_diagram.png"), dpi=150)
    plt.close(fig)

    # Figure 2: Linear A vs Linear B Matched Morphological Boundary Profile + Matched-343 Comparison
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.0))

    ax = axes[0]
    ab = res["linear_ab_boundary_audit"]
    pos_keys = ["FIRST", "MID", "LAST"]
    x = np.arange(len(pos_keys))
    w = 0.21
    la_ht = [ab["LinearA_HT_to_Other_pos"][k] for k in pos_keys]
    la_ot = [ab["LinearA_Other_to_HT_pos"][k] for k in pos_keys]
    lb_m = [ab["LinearB_Matched_SampleLen_Py_to_Kn"]["pos_mean"][k] for k in pos_keys]
    lb_e = [ab["LinearB_Matched_SampleLen_Py_to_Kn"]["pos_sd"][k] for k in pos_keys]
    lb_m2 = [ab["LinearB_Matched_SampleLen_Kn_to_Py"]["pos_mean"][k] for k in pos_keys]
    lb_e2 = [ab["LinearB_Matched_SampleLen_Kn_to_Py"]["pos_sd"][k] for k in pos_keys]
    ax.axhline(0.0, color="#333333", linewidth=0.9)
    ax.bar(x - 1.5*w, la_ht, w, color="#41ab5d", label="Linear A (HT->Other, N=343)")
    ax.bar(x - 0.5*w, la_ot, w, color="#a1d99b", label="Linear A (Other->HT, N=319)")
    ax.bar(x + 0.5*w, lb_m, w, yerr=lb_e, capsize=3, color="#005a32", label="Linear B Matched (Py->Kn, N=343)")
    ax.bar(x + 1.5*w, lb_m2, w, yerr=lb_e2, capsize=3, color="#238b45", label="Linear B Matched (Kn->Py, N=343)")
    for i, k in enumerate(pos_keys):
        ax.text(i - 1.5*w, la_ht[i] + (0.012 if la_ht[i] >= 0 else -0.026), f"{la_ht[i]:+.2f}",
                ha="center", fontsize=7.5, fontweight="bold", color="#1b7837")
        ax.text(i + 0.5*w, lb_m[i] + lb_e[i] + 0.012, f"{lb_m[i]:+.2f}",
                ha="center", fontsize=7.5, fontweight="bold", color="#005a32")
    ax.set_xticks(x)
    ax.set_xticklabels(["Word-Initial\n(FIRST)", "Word-Internal\n(MID)", "Word-Final\n(LAST / Inflection)"], fontsize=8.8)
    ax.set_ylabel("Position-Resolved Entropy Reduction (bits/sign)")
    ax.set_ylim(-0.13, 0.44)
    ax.set_title("A. Linear A vs Linear B Boundary Gap (Exact N & Word-Length Matched)")
    ax.legend(loc="upper left", fontsize=7.3, frameon=True, ncol=2)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    ax = axes[1]
    M = res["matched_343"]
    m_order = [
        ("LinearA_Words_V128", "Lin. A\nV=128"),
        ("LinearA_Words_V87", "Lin. A\nV=87"),
        ("LinearB_Words_V87", "Lin. B*\nV=87"),
        ("ProtoElamite_M_V373", "P-Elam.\nM-sign"),
        ("UrukIII_QPC_V436", "Uruk III*\nQPC"),
        ("Indus_Dist_V128", "Indus\nV=128"),
        ("Indus_ICIT_V641", "Indus\nV=641"),
        ("UrIII_Seals_WORD", "UrIII Seal*\n[WORD]"),
        ("UrIII_Admin_SIGN", "UrIII Adm*\n[SIGN]"),
        ("UrIII_Seals_SIGN", "UrIII Seal*\n[SIGN]"),
    ]
    xm = np.arange(len(m_order))
    wm = 0.38
    sl_m = [M[k]["slot_mean"] for k, _ in m_order]
    sl_e = [M[k]["slot_sd"] for k, _ in m_order]
    ms_m = [M[k]["ms_mean"] for k, _ in m_order]
    ms_e = [M[k]["ms_sd"] for k, _ in m_order]
    ax.axhline(0.0, color="#333333", linewidth=0.8)
    ax.bar(xm - wm/2, sl_m, wm, yerr=sl_e, capsize=2, color="#f39c12", label="Fixed-Slot Gain (Uni - Slot)")
    ax.bar(xm + wm/2, ms_m, wm, yerr=ms_e, capsize=2, color="#1f5a96", label="Net Pairwise Beyond Slot (Mix - Slot)")
    for i, (k, _) in enumerate(m_order):
        if ms_m[i] >= 0.30:
            ax.text(i + wm/2, ms_m[i] + ms_e[i] + 0.03, f"{ms_m[i]:.2f}", ha="center", va="bottom",
                    fontsize=7.3, fontweight="bold", color="#1f5a96")
    ax.set_xticks(xm)
    ax.set_xticklabels([lbl for _, lbl in m_order], fontsize=7.0)
    ax.set_ylabel("Cross-Site Gain at Exact N_train=343 (bits/sign)")
    ax.set_ylim(-0.08, 1.62)
    ax.set_title("B. Apples-to-Apples Matched Sample Size (N_train=343, * = Deciphered/Archaic)")
    ax.legend(loc="upper left", fontsize=8.0, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig2_linear_ab_boundary_and_granularity.png"), dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="6-script calibrated 2D syntax phase diagram & Linear A/B boundary audit")
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--surrogates", type=int, default=30)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(args.datadir, exist_ok=True)
    raw_bytes = {}
    sha256 = {}
    if args.download:
        import requests
        h = {"User-Agent": "OpenSciLang-Research/1.0"}
        for fn, u in URLS.items():
            r = requests.get(u, timeout=30, headers=h)
            r.raise_for_status()
            raw_bytes[fn] = r.content
            sha256[fn] = hashlib.sha256(r.content).hexdigest()
    else:
        for fn in URLS:
            p = os.path.join(args.datadir, fn)
            b = open(p, "rb").read()
            raw_bytes[fn] = b
            sha256[fn] = hashlib.sha256(b).hexdigest()

    # Load all 6 corpora
    ind_corpus, canon_map = load_indus(raw_bytes["indus_inscriptions.csv"], raw_bytes["indus_xlits.csv"])
    la_words, la_lines = parse_linear_a(load_js_map(raw_bytes["LinearAInscriptions.js"]))
    lb_words, lb_lines = parse_linear_b(load_js_map(raw_bytes["LinearBInscriptions.js"]))
    pe_items = load_pe_msigns(raw_bytes["proto_elamite.atf"])
    qpc_items = load_uruk3_qpc(raw_bytes["uruk3_qpc.atf"])

    ur3_cities = {}
    for c in ("umma", "girsu", "drehem", "nippur"):
        ur3_cities[c] = parse_ur3_city(raw_bytes[f"ur3_{c}.atf"])

    # Prepare unseen cross-site / cross-volume pools
    # 1. Indus (ICIT 641, Canon 229, Dist 128, Pottery within)
    tr_ind_raw = [x["seq"] for x in ind_corpus if x["site"] != "Mohenjo-daro"]
    te_ind_raw = [x["seq"] for x in ind_corpus if x["site"] == "Mohenjo-daro"]
    v_ind_all = {s for x in ind_corpus for s in x["seq"]}
    map_128 = build_distributional_merge_map(tr_ind_raw, v_ind_all, 128)
    ind_641 = dedup_unseen(tr_ind_raw, te_ind_raw)
    ind_229 = dedup_unseen([tuple(canon_map.get(s, s) for s in seq) for seq in tr_ind_raw],
                           [tuple(canon_map.get(s, s) for s in seq) for seq in te_ind_raw])
    ind_128 = dedup_unseen([tuple(map_128.get(s, s) for s in seq) for seq in tr_ind_raw],
                           [tuple(map_128.get(s, s) for s in seq) for seq in te_ind_raw])
    pot_all = [x["seq"] for x in ind_corpus if x["type"] == "POT:T:g"]
    ind_pot = (pot_all[::2], pot_all[1::2], v_ind_all)

    # 2. Linear A (Words HT->Other, Other->HT; Lines HT->Other; V=87 matched to Linear B)
    la_w_ho = dedup_unseen([s for st, s in la_words if st == "Haghia Triada"],
                           [s for st, s in la_words if st != "Haghia Triada"])
    la_w_oh = dedup_unseen([s for st, s in la_words if st != "Haghia Triada"],
                           [s for st, s in la_words if st == "Haghia Triada"])
    la_l_ho = dedup_unseen([s for st, s in la_lines if st == "Haghia Triada"],
                           [s for st, s in la_lines if st != "Haghia Triada"])
    map_la87 = build_distributional_merge_map(la_w_ho[0], la_w_ho[2], 87)
    la_w_87 = dedup_unseen([tuple(map_la87.get(s, s) for s in seq) for seq in la_w_ho[0]],
                           [tuple(map_la87.get(s, s) for s in seq) for seq in la_w_ho[1]])

    # 3. Linear B (Words Py->Kn, Kn->Py; Lines Py->Kn full & len<=8)
    lb_w_pk = dedup_unseen([s for st, s in lb_words if st == "Pylos"],
                           [s for st, s in lb_words if st == "Knossos"])
    lb_w_kp = dedup_unseen([s for st, s in lb_words if st == "Knossos"],
                           [s for st, s in lb_words if st == "Pylos"])
    lb_l_pk = dedup_unseen([s for st, s in lb_lines if st == "Pylos"],
                           [s for st, s in lb_lines if st == "Knossos"])
    lb_l8_pk = dedup_unseen([s for st, s in lb_lines if st == "Pylos" and len(s) <= 8],
                            [s for st, s in lb_lines if st == "Knossos" and len(s) <= 8])

    # 4. Proto-Elamite & 5. Proto-Cuneiform Uruk III
    pe_pool = dedup_unseen([s for v, s in pe_items if v == "early"], [s for v, s in pe_items if v == "late"])
    qpc_pool = dedup_unseen([s for sp, s in qpc_items if sp == 0], [s for sp, s in qpc_items if sp == 1])

    # 6. Sumerian Ur III (Cross-City: Nippur <-> Umma+Girsu+Drehem AND Umma -> Girsu)
    ur3_seal_s_cross = dedup_unseen(
        ur3_cities["umma"][0] + ur3_cities["girsu"][0] + ur3_cities["drehem"][0],
        ur3_cities["nippur"][0],
    )
    ur3_seal_s_rev = dedup_unseen(
        ur3_cities["nippur"][0],
        ur3_cities["umma"][0] + ur3_cities["girsu"][0] + ur3_cities["drehem"][0],
    )
    ur3_seal_w_cross = dedup_unseen(
        ur3_cities["umma"][1] + ur3_cities["girsu"][1] + ur3_cities["drehem"][1],
        ur3_cities["nippur"][1],
    )
    ur3_admin_s_cross = dedup_unseen(
        (ur3_cities["umma"][2] + ur3_cities["girsu"][2] + ur3_cities["drehem"][2])[:6000],
        ur3_cities["nippur"][2][:6000],
    )

    # Evaluate all systems with dual controls + directional asymmetry CIs
    specs = [
        ("Indus_ICIT_641", ind_641, 101),
        ("Indus_Canon_229", ind_229, 102),
        ("Indus_Dist_128", ind_128, 103),
        ("Indus_Pottery_Within", ind_pot, 104),
        ("LinearA_Words_HT->Other", la_w_ho, 201),
        ("LinearA_Words_Other->HT", la_w_oh, 202),
        ("LinearA_Words_V87_HT->Other", la_w_87, 203),
        ("LinearA_Lines_HT->Other", la_l_ho, 204),
        ("LinearB_Words_Py->Kn", lb_w_pk, 301),
        ("LinearB_Words_Kn->Py", lb_w_kp, 302),
        ("LinearB_Lines_Full_Py->Kn", lb_l_pk, 303),
        ("LinearB_Lines_Len2-8_Py->Kn", lb_l8_pk, 304),
        ("ProtoElamite_M_Full", pe_pool, 401),
        ("UrukIII_QPC_Signs", qpc_pool, 501),
        ("UrIII_Seals_SIGN_CrossCity", ur3_seal_s_cross, 601),
        ("UrIII_Seals_SIGN_Nippur->Other", ur3_seal_s_rev, 602),
        ("UrIII_Seals_WORD_CrossCity", ur3_seal_w_cross, 603),
        ("UrIII_Admin_SIGN_CrossCity", ur3_admin_s_cross, 604),
    ]
    systems = {}
    for name, (tr, te, vs), sd in specs:
        systems[name] = eval_with_asymmetry(tr, te, vs, n_ctrl=args.surrogates, seed=sd)
        f = systems[name]["forward"]
        print(f"  {name:32s} V={f['vocab_size']:4d} tr={f['n_train']:4d} te={f['n_test']:4d} L={f['mean_len_test']:.2f} "
              f"| slot={f['gain_slot']:+.4f} bi={f['gain_bi']:+.4f} MS={f['gain_mix_over_slot']:+.4f} "
              f"({systems[name]['z_mix_over_slot']:+.1f}s) asym={systems[name]['asym_bi_bwd_minus_fwd']:+.4f}")

    # Linear A vs Linear B Exact Sample-Size + Word-Length Matched Morphological Boundary Audit
    la_tr_lens = collections.Counter(len(s) for s in la_w_ho[0])
    la_te_lens = collections.Counter(len(s) for s in la_w_ho[1])

    def run_len_matched_lb(tr_pool, te_pool, vset, seed=701, n_rep=20):
        tr_by_l = collections.defaultdict(list)
        te_by_l = collections.defaultdict(list)
        for s in tr_pool: tr_by_l[len(s)].append(s)
        for s in te_pool: te_by_l[len(s)].append(s)
        rng = random.Random(seed)
        sl, bi, ms = [], [], []
        pos_agg = collections.defaultdict(list)
        for _ in range(n_rep):
            tr_m = [s for L, c in la_tr_lens.items() for s in rng.sample(tr_by_l[L], min(c, len(tr_by_l[L])))]
            te_m = [s for L, c in la_te_lens.items() for s in rng.sample(te_by_l[L], min(c, len(te_by_l[L])))]
            r = eval_steelman_jm(tr_m, te_m, vset, "forward")
            sl.append(r["gain_slot"]); bi.append(r["gain_bi"]); ms.append(r["gain_mix_over_slot"])
            for k, v in r["pos_slot_gain"].items():
                pos_agg[k].append(v)
        return {
            "n_rep": n_rep,
            "slot_mean": round(float(np.mean(sl)), 4), "slot_sd": round(float(np.std(sl)), 4),
            "bi_mean": round(float(np.mean(bi)), 4), "bi_sd": round(float(np.std(bi)), 4),
            "ms_mean": round(float(np.mean(ms)), 4), "ms_sd": round(float(np.std(ms)), 4),
            "pos_mean": {k: round(float(np.mean(v)), 4) for k, v in pos_agg.items()},
            "pos_sd": {k: round(float(np.std(v)), 4) for k, v in pos_agg.items()},
        }

    lb_ml_pk = run_len_matched_lb(*lb_w_pk, seed=701, n_rep=20)
    lb_ml_kp = run_len_matched_lb(*lb_w_kp, seed=702, n_rep=20)
    linear_ab_boundary = {
        "LinearA_HT_to_Other_pos": systems["LinearA_Words_HT->Other"]["forward"]["pos_slot_gain"],
        "LinearA_Other_to_HT_pos": systems["LinearA_Words_Other->HT"]["forward"]["pos_slot_gain"],
        "LinearA_V87_HT_to_Other_pos": systems["LinearA_Words_V87_HT->Other"]["forward"]["pos_slot_gain"],
        "LinearB_Full_Py_to_Kn_pos": systems["LinearB_Words_Py->Kn"]["forward"]["pos_slot_gain"],
        "LinearB_Full_Kn_to_Py_pos": systems["LinearB_Words_Kn->Py"]["forward"]["pos_slot_gain"],
        "LinearB_Matched_SampleLen_Py_to_Kn": lb_ml_pk,
        "LinearB_Matched_SampleLen_Kn_to_Py": lb_ml_kp,
    }

    # Strict Sample-Size Matched (N_train=343, N_test=301, 20 repeats) across all 6 scripts
    matched_343 = {
        "LinearA_Words_V128": {
            "n_train": 343, "n_test": 301, "n_rep": 1,
            "slot_mean": systems["LinearA_Words_HT->Other"]["forward"]["gain_slot"], "slot_sd": 0.0,
            "bi_mean": systems["LinearA_Words_HT->Other"]["forward"]["gain_bi"], "bi_sd": 0.0,
            "ms_mean": systems["LinearA_Words_HT->Other"]["forward"]["gain_mix_over_slot"], "ms_sd": 0.0,
        },
        "LinearA_Words_V87": {
            "n_train": systems["LinearA_Words_V87_HT->Other"]["forward"]["n_train"],
            "n_test": systems["LinearA_Words_V87_HT->Other"]["forward"]["n_test"], "n_rep": 1,
            "slot_mean": systems["LinearA_Words_V87_HT->Other"]["forward"]["gain_slot"], "slot_sd": 0.0,
            "bi_mean": systems["LinearA_Words_V87_HT->Other"]["forward"]["gain_bi"], "bi_sd": 0.0,
            "ms_mean": systems["LinearA_Words_V87_HT->Other"]["forward"]["gain_mix_over_slot"], "ms_sd": 0.0,
        },
        "LinearB_Words_V87": matched_subsample(*lb_w_pk, 343, 301, 20, 801),
        "ProtoElamite_M_V373": matched_subsample(*pe_pool, 343, 301, 20, 802),
        "UrukIII_QPC_V436": matched_subsample(*qpc_pool, 343, 301, 20, 803),
        "Indus_Dist_V128": matched_subsample(*ind_128, 343, 301, 20, 804),
        "Indus_ICIT_V641": matched_subsample(*ind_641, 343, 301, 20, 805),
        "UrIII_Seals_WORD": matched_subsample(*ur3_seal_w_cross, 343, 301, 20, 806),
        "UrIII_Seals_SIGN": matched_subsample(*ur3_seal_s_cross, 343, 301, 20, 807),
        "UrIII_Admin_SIGN": matched_subsample(*ur3_admin_s_cross, 343, 301, 20, 808),
    }

    results = {
        "source_urls": URLS,
        "source_sha256": sha256,
        "systems": systems,
        "linear_ab_boundary_audit": linear_ab_boundary,
        "matched_343": matched_343,
    }

    json_path = os.path.join(args.outdir, "six_script_phase_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    csv_path = os.path.join(args.outdir, "six_script_phase_summary.csv")
    csv_rows = []
    for name, d in systems.items():
        f = d["forward"]; b = d["backward"]
        csv_rows.append({
            "system": name, "vocab": f["vocab_size"], "n_train": f["n_train"], "n_test": f["n_test"],
            "mean_len": f["mean_len_test"], "slot_gain": f["gain_slot"], "bi_fwd": f["gain_bi"],
            "bi_bwd": b["gain_bi"], "mix_minus_slot": f["gain_mix_over_slot"],
            "z_vs_slot_surr": d["z_mix_over_slot"],
            "asym_bi_bwd_minus_fwd": d["asym_bi_bwd_minus_fwd"],
            "asym_bi_ci95_lo": d["asym_bi_ci95"][0], "asym_bi_ci95_hi": d["asym_bi_ci95"][1],
        })
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    make_figures(results, args.outdir)
    print(f"\nWrote {json_path}, {csv_path}, and figs 1 & 2.")
    print("Linear A vs Linear B Matched Boundary Summary:")
    print(json.dumps(linear_ab_boundary, indent=2))


if __name__ == "__main__":
    main()
