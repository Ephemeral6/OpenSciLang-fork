#!/usr/bin/env python3
"""
Six-Script Deciphered-Anchor Syntax Phase Diagram & Granularity Deconfounding
=============================================================================
Calibrates the Bronze Age 2D syntax phase diagram (Fixed-Slot Gain vs Net
Bigram Gain over Fixed-Slot, `eval_steelman_jm` + 30x dual Monte Carlo negative
controls) by adding three deciphered / semi-deciphered historical anchors to
the three undeciphered scripts studied in Round 2 (20261231-035807-...-111e):

  Deciphered / Semi-Deciphered Anchors:
    1. Mycenaean Greek Linear B (mwenge/linearb.xyz, BSD-3-Clause, 5,889 docs)
       evaluated at BOTH word-level (Knossos <-> Pylos) AND scriptio-continua
       multi-word line level (stripping word dividers, L in [3, 12]).
    2. Ur III Sumerian Cylinder Seals (CDLI Public Domain, 5 cities: Umma,
       Girsu, Nippur, Ur, Puzrisz-Dagan; 1,990 @seal impressions -> 616 unique
       unbroken seals) — exact Bronze Age archaeological counterpart of Indus
       seals (personal name + title + patronymic + royal dedication).
    3. Uruk III Proto-Cuneiform (CDLI Public Domain, 1,777 tablets -> 1,271
       unique unbroken non-numerical sign rows) — direct Mesopotamian twin of
       Proto-Elamite (~3100 BC).

  Undeciphered Systems (same code & ruler):
    4. Minoan Linear A (mwenge/lineara.xyz, Public Domain, word-level).
    5. Proto-Elamite non-numerical M-sign rows (CDLI Public Domain).
    6. Indus Valley Script (field-cady/indus_valley_script_corpus, MIT;
       ICIT-641, Canonical-229, and Pottery Graffiti).

Includes strict sample-size-matched subsampling (N_train=250, N_test=150, 20x),
length-window control (L in [3, 8]), and forward-vs-backward directional
asymmetry across all six scripts.

Usage:
  python six_script_anchored_phase.py --datadir .local-data --outdir .local-data/out
  python six_script_anchored_phase.py --download --outdir .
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
import urllib.parse
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


URLS = {
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "LinearAInscriptions.js": "https://raw.githubusercontent.com/mwenge/lineara.xyz/master/LinearAInscriptions.js",
    "indus_inscriptions.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/inscriptions.csv",
    "indus_xlits.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/xlits.csv",
    "proto_elamite.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000",
    "uruk3.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Uruk+III+%28ca.+3200-3000+BC%29&format=atf&aspect=inscriptions&limit=2000",
}
UR3_SITES = [
    ("umma", "Umma (mod. Tell Jokha)"),
    ("girsu", "Girsu (mod. Tello)"),
    ("drehem", "Puzriš-Dagan (mod. Drehem)"),
    ("nippur", "Nippur (mod. Nuffar)"),
    ("ur", "Ur (mod. Tell Muqayyar)"),
]


def ensure_downloads(datadir: str):
    os.makedirs(datadir, exist_ok=True)
    for fname, url in URLS.items():
        path = os.path.join(datadir, fname)
        if not os.path.exists(path):
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(path, "wb").write(r.read())
    for slug, prov in UR3_SITES:
        path = os.path.join(datadir, f"ur3_seals_{slug}.atf")
        if not os.path.exists(path):
            q = urllib.parse.urlencode({
                "f[period][0]": "Ur III (ca. 2100-2000 BC)",
                "f[provenience][0]": prov,
                "transliteration": "@seal",
                "format": "atf",
                "aspect": "inscriptions",
                "limit": "1500",
            })
            req = urllib.request.Request("https://cdli.earth/search?" + q, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(path, "wb").write(r.read())


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def eval_steelman_jm(train_seqs, test_seqs, vocab_set, direction="forward"):
    """Exact same steelmanned hierarchical Jelinek-Mercer ruler as R1/R2."""
    V_eff = len(vocab_set)
    prep = lambda seqs: [tuple(reversed(s)) if direction == "backward" else s for s in seqs]
    tr_all = prep(train_seqs)
    te_all = prep(test_seqs)

    tr_sub = [s for idx, s in enumerate(tr_all) if idx % 5 != 0]
    va_sub = [s for idx, s in enumerate(tr_all) if idx % 5 == 0]
    if len(va_sub) < 10:
        tr_sub, va_sub = tr_all, tr_all

    def count_all(seqs):
        uni = collections.Counter(); tot = 0
        bi = collections.defaultdict(collections.Counter); bi_tot = collections.Counter()
        s3 = collections.defaultdict(collections.Counter); s3_tot = collections.Counter()
        s5 = collections.defaultdict(collections.Counter); s5_tot = collections.Counter()
        se = collections.defaultdict(collections.Counter); se_tot = collections.Counter()
        for seq in seqs:
            L = len(seq)
            for i, s in enumerate(seq):
                uni[s] += 1; tot += 1
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                bi[p1][s] += 1; bi_tot[p1] += 1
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

    def eval_full(cnts, seqs, a_u, slot_w, wb, wm):
        uni, tot, bi, bit, s3, s3t, s5, s5t, se, setot = cnts
        we, w5, w3 = slot_w
        wu = 1.0 - we - w5 - w3
        ce = collections.defaultdict(float)
        ce1 = collections.defaultdict(float)
        n = n1 = 0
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
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                pb_mle = bi[p1][s] / bit[p1] if bit[p1] else pu
                pb = wb * pb_mle + (1.0 - wb) * pu
                pm = wm * pb + (1.0 - wm) * ps
                for k, p in [("uni", pu), ("slot", ps), ("bi", pb), ("mix", pm)]:
                    v = -math.log2(p)
                    ce[k] += v
                    if i >= 1:
                        ce1[k] += v
                n += 1
                if i >= 1:
                    n1 += 1
        return {
            "n_train": len(tr_all), "n_test": len(te_all), "n_tokens": n, "vocab_size": V_eff,
            "mean_len_test": round(n / max(1, len(te_all)), 2),
            "H_uni": round(ce["uni"] / n, 4),
            "H_slot": round(ce["slot"] / n, 4),
            "H_bi": round(ce["bi"] / n, 4),
            "H_mix": round(ce["mix"] / n, 4),
            "gain_slot": round((ce["uni"] - ce["slot"]) / n, 4),
            "gain_bi": round((ce["uni"] - ce["bi"]) / n, 4),
            "gain_mix_over_slot": round((ce["slot"] - ce["mix"]) / n, 4),
            "i1_gain_mix_over_slot": round((ce1["slot"] - ce1["mix"]) / max(1, n1), 4),
        }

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
    return eval_full(c_full, te_all, best_a, best_sw, best_wb, best_wm)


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


def load_js_map(path: str):
    raw = open(path, "r", encoding="utf-8").read()
    start = raw.index("var inscriptions = new Map(") + len("var inscriptions = new Map(")
    s = raw[start:]
    s = re.sub(r"\\U([0-9a-fA-F]{8})", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r",\s*([\]\}])", r"\1", s)
    data, _ = json.JSONDecoder().raw_decode(s.lstrip())
    return data


def split_unseen(tr_list, te_list):
    tr_u = sorted(set(tr_list))
    tr_set = set(tr_u)
    te_u = sorted(set(s for s in te_list if s not in tr_set))
    return tr_u, te_u


def tokenize_sumerian_signs(full_text: str):
    toks, buf, in_pipe = [], [], False
    for ch in full_text:
        if ch == "|":
            in_pipe = not in_pipe
            buf.append(ch)
        elif not in_pipe and ch in " \t\n-.{}":
            if buf:
                toks.append("".join(buf))
                buf = []
        else:
            buf.append(ch)
    if buf:
        toks.append("".join(buf))
    return [t for t in toks if t and not re.match(r"^\d+\(", t)]


def load_all_corpora(datadir: str):
    lb = load_js_map(os.path.join(datadir, "LinearBInscriptions.js"))
    lb_w_kn, lb_w_py, lb_l_kn, lb_l_py = [], [], [], []
    for _, obj in lb:
        site = obj.get("site", "")
        cur = []
        def flush_lb():
            if len(cur) >= 2:
                flat = tuple(c for w in cur for c in w)
                if 3 <= len(flat) <= 12:
                    if site == "Knossos": lb_l_kn.append(flat)
                    elif site == "Pylos": lb_l_py.append(flat)
        for w in obj.get("words", []):
            if w == "\n":
                flush_lb(); cur = []; continue
            if w in ("𐄁", " ", "", ","):
                continue
            chs = [c for c in w if 0x10000 <= ord(c) <= 0x1005D]
            if len(chs) >= 2 and len(chs) == len(w.strip()):
                t = tuple(chs)
                if site == "Knossos": lb_w_kn.append(t)
                elif site == "Pylos": lb_w_py.append(t)
                cur.append(t)
            else:
                flush_lb(); cur = []
        flush_lb()

    la = load_js_map(os.path.join(datadir, "LinearAInscriptions.js"))
    la_w_ht, la_w_oth = [], []
    for _, obj in la:
        site = obj.get("site", "")
        for w in obj.get("words", []):
            chs = [c for c in w if 0x10600 <= ord(c) <= 0x10736]
            if len(chs) >= 2 and len(chs) == len(w.strip()):
                (la_w_ht if site == "Haghia Triada" else la_w_oth).append(tuple(chs))

    pe_early, pe_late = [], []
    txt_pe = open(os.path.join(datadir, "proto_elamite.atf"), "r", encoding="utf-8", errors="replace").read()
    for blk in re.split(r"(?m)^&P", txt_pe)[1:]:
        hdr = blk.splitlines()[0]
        is_early = bool(re.search(r"MDP\s*(06|17)\b", hdr))
        for line in blk.splitlines():
            m = re.match(r"^(\d+[a-zA-Z]?)['\"]*\.\s*(.*)$", line.strip())
            if not m: continue
            left = m.group(2).rsplit(",", 1)[0] if "," in m.group(2) else m.group(2)
            if "[" in left or "]" in left or "..." in left: continue
            toks = re.findall(r"(?:\|[A-Z0-9~_+()]+\||M\d+(?:~[a-z0-9]+)?)", left)
            toks = [t.split("~")[0] for t in toks]
            if 2 <= len(toks) <= 12:
                (pe_early if is_early else pe_late).append(tuple(toks))

    u3_a, u3_b = [], []
    txt_u3 = open(os.path.join(datadir, "uruk3.atf"), "r", encoding="utf-8", errors="replace").read()
    for blk in re.split(r"(?m)^&P", txt_u3)[1:]:
        pid = blk.split()[0]
        bucket = int(hashlib.sha256(pid.encode()).hexdigest()[:8], 16) % 2
        for line in blk.splitlines():
            m = re.match(r"^(\d+[a-z]?)\.\s*(.*)$", line.strip())
            if not m: continue
            body = m.group(2)
            if "[" in body or "]" in body or "..." in body: continue
            body = re.sub(r">>.*$", "", body).strip()
            right = body.split(",", 1)[1].strip() if "," in body else body
            right = re.sub(r"\b\d+\(N[A-Za-z0-9~@_]+\)[#?!]*", "", right)
            if re.search(r"\bX\b|\bx\b|\bn\b", right): continue
            toks = [re.sub(r"[#?!*]", "", t) for t in right.split()]
            toks = [t for t in toks if t and re.match(r"^[A-Z0-9|~_+@a-z]+$", t) and any(c.isupper() for c in t)]
            if 2 <= len(toks) <= 12:
                (u3_a if bucket == 0 else u3_b).append(tuple(toks))

    ur3_by_site = collections.defaultdict(list)
    ur3_raw_seals = 0
    for slug, _ in UR3_SITES:
        txt = open(os.path.join(datadir, f"ur3_seals_{slug}.atf"), "r", encoding="utf-8", errors="replace").read()
        for blk in re.split(r"(?m)^&P", txt)[1:]:
            for sb in re.split(r"(?m)^@seal\b[^\n]*", blk)[1:]:
                ur3_raw_seals += 1
                sb = re.split(r"(?m)^@(?!column\b)", sb)[0]
                if re.search(r"^\$.*(broken|missing|destroyed|blank|uninscribed|erased)", sb, re.M | re.I):
                    continue
                if "[" in sb or "]" in sb or "..." in sb:
                    continue
                lines, bad = [], False
                for line in sb.splitlines():
                    m = re.match(r"^(\d+[a-z]?)\.\s*(.*)$", line.strip())
                    if not m: continue
                    body = m.group(2).strip()
                    if not body or re.search(r"(?<![a-z0-9])x(?![a-z0-9])", body):
                        bad = True; break
                    lines.append(re.sub(r"[#?!*<>]", "", body))
                if bad or not lines: continue
                toks = tokenize_sumerian_signs(" ".join(lines))
                if 2 <= len(toks) <= 20:
                    ur3_by_site[slug].append(tuple(toks))

    xlit_map = {}
    with open(os.path.join(datadir, "indus_xlits.csv"), "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            src = r.get("sign", "").strip().zfill(3)
            can = r.get("canonical", "").strip()
            if src and can:
                xlit_map[src] = can.zfill(3) if can.isdigit() else can
    ind_tr, ind_te, ind_tr_c, ind_te_c, ind_pot = [], [], [], [], []
    with open(os.path.join(datadir, "indus_inscriptions.csv"), "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["complete"].strip() != "Y": continue
            s = re.findall(r"\d{3}", r["text"].strip())
            if len(s) < 2 or "000" in s: continue
            seq = tuple(reversed(s))
            seq_c = tuple(xlit_map.get(x, x) for x in seq)
            site = r["site"].strip()
            art = r["type"].strip()
            if art == "POT:T:g":
                ind_pot.append(seq)
            if site == "Mohenjo-daro":
                ind_te.append(seq); ind_te_c.append(seq_c)
            else:
                ind_tr.append(seq); ind_tr_c.append(seq_c)

    return {
        "lb_w_kn": lb_w_kn, "lb_w_py": lb_w_py,
        "lb_l_kn": lb_l_kn, "lb_l_py": lb_l_py,
        "la_w_ht": la_w_ht, "la_w_oth": la_w_oth,
        "pe_early": pe_early, "pe_late": pe_late,
        "u3_a": u3_a, "u3_b": u3_b,
        "ur3_by_site": dict(ur3_by_site), "ur3_raw_seals": ur3_raw_seals,
        "ind_tr": ind_tr, "ind_te": ind_te,
        "ind_tr_c": ind_tr_c, "ind_te_c": ind_te_c,
        "ind_pot": ind_pot,
    }


def run_matched_subsampling(tr, te, n_tr, n_te, n_rep=20, seed=42):
    rng = random.Random(seed)
    slots, bis, mss, bfs = [], [], [], []
    for _ in range(n_rep):
        tr_s = rng.sample(tr, n_tr)
        te_s = rng.sample(te, n_te)
        vset = set(c for s in tr_s + te_s for c in s)
        rf = eval_steelman_jm(tr_s, te_s, vset, "forward")
        rb = eval_steelman_jm(tr_s, te_s, vset, "backward")
        slots.append(rf["gain_slot"])
        bis.append(rf["gain_bi"])
        mss.append(rf["gain_mix_over_slot"])
        bfs.append(rb["gain_bi"] - rf["gain_bi"])
    return {
        "n_tr": n_tr, "n_te": n_te, "n_rep": n_rep,
        "slot_mean": round(float(np.mean(slots)), 4), "slot_sd": round(float(np.std(slots)), 4),
        "bi_mean": round(float(np.mean(bis)), 4), "bi_sd": round(float(np.std(bis)), 4),
        "ms_mean": round(float(np.mean(mss)), 4), "ms_sd": round(float(np.std(mss)), 4),
        "bf_mean": round(float(np.mean(bfs)), 4), "bf_sd": round(float(np.std(bfs)), 4),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--outdir", default=".local-data/out")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    if args.download:
        ensure_downloads(args.datadir)

    corp = load_all_corpora(args.datadir)
    ur3 = corp["ur3_by_site"]
    ur3_non_nip = ur3["umma"] + ur3["girsu"] + ur3["ur"] + ur3["drehem"]
    ur3_non_umm = ur3["nippur"] + ur3["girsu"] + ur3["ur"] + ur3["drehem"]

    pot_u = sorted(set(corp["ind_pot"]))
    pot_tr = [s for i, s in enumerate(pot_u) if i % 2 == 0]
    pot_te = [s for i, s in enumerate(pot_u) if i % 2 == 1]

    configs = [
        ("LinearB_Words_Kn2Py", "Deciphered", "Linear B Words (Kn->Py)", *split_unseen(corp["lb_w_kn"], corp["lb_w_py"])),
        ("LinearB_Words_Py2Kn", "Deciphered", "Linear B Words (Py->Kn)", *split_unseen(corp["lb_w_py"], corp["lb_w_kn"])),
        ("LinearB_Lines_Kn2Py", "Deciphered", "Linear B Unseg. Lines (Kn->Py)", *split_unseen(corp["lb_l_kn"], corp["lb_l_py"])),
        ("LinearB_Lines_Py2Kn", "Deciphered", "Linear B Unseg. Lines (Py->Kn)", *split_unseen(corp["lb_l_py"], corp["lb_l_kn"])),
        ("UrIII_Seals_2Nippur", "Deciphered", "Ur III Sumerian Seals (->Nippur)", *split_unseen(ur3_non_nip, ur3["nippur"])),
        ("UrIII_Seals_2Umma", "Deciphered", "Ur III Sumerian Seals (->Umma)", *split_unseen(ur3_non_umm, ur3["umma"])),
        ("UrIII_Seals_L10_2Nippur", "Deciphered", "Ur III Seals L<=10 (->Nippur)", *split_unseen(
            [x for x in ur3_non_nip if len(x) <= 10], [x for x in ur3["nippur"] if len(x) <= 10])),
        ("UrukIII_ProtoCuneiform", "Semi-Deciph.", "Uruk III Proto-Cuneiform", *split_unseen(corp["u3_a"], corp["u3_b"])),
        ("LinearA_Words_HT2Oth", "Undeciphered", "Linear A Words (HT->Other)", *split_unseen(corp["la_w_ht"], corp["la_w_oth"])),
        ("LinearA_Words_Oth2HT", "Undeciphered", "Linear A Words (Other->HT)", *split_unseen(corp["la_w_oth"], corp["la_w_ht"])),
        ("ProtoElamite_M", "Undeciphered", "Proto-Elamite M-Signs", *split_unseen(corp["pe_early"], corp["pe_late"])),
        ("Indus_ICIT641", "Undeciphered", "Indus ICIT-641 (->MohD)", *split_unseen(corp["ind_tr"], corp["ind_te"])),
        ("Indus_Canon229", "Undeciphered", "Indus Canonical-229 (->MohD)", *split_unseen(corp["ind_tr_c"], corp["ind_te_c"])),
        ("Indus_Pottery", "Undeciphered", "Indus Pottery Graffiti (50/50)", pot_tr, pot_te),
    ]

    full_results = {}
    csv_rows = []
    print("Running full-scale 6-script evaluations + 30x dual negative controls...")
    for key, status, label, tr, te in configs:
        vset = set(c for s in tr + te for c in s)
        rf = eval_steelman_jm(tr, te, vset, "forward")
        rb = eval_steelman_jm(tr, te, vset, "backward")
        ctrl = run_controls(tr, te, vset, n_runs=30, seed=42) if key != "Indus_Pottery" else None
        z_ms = None
        if ctrl and ctrl["slot_surr_ms_sd"] > 0:
            z_ms = round((rf["gain_mix_over_slot"] - ctrl["slot_surr_ms_mean"]) / ctrl["slot_surr_ms_sd"], 2)
        bf_bi = round(rb["gain_bi"] - rf["gain_bi"], 4)
        bf_ms = round(rb["gain_mix_over_slot"] - rf["gain_mix_over_slot"], 4)
        rec = {
            "key": key, "status": status, "label": label,
            "forward": rf, "backward": rb,
            "asym_bi_B_minus_F": bf_bi, "asym_ms_B_minus_F": bf_ms,
            "controls": ctrl, "z_ms_vs_slot_null": z_ms,
        }
        full_results[key] = rec
        csv_rows.append({
            "key": key, "status": status, "label": label,
            "n_train": rf["n_train"], "n_test": rf["n_test"],
            "mean_len": rf["mean_len_test"], "vocab": rf["vocab_size"],
            "gain_slot": rf["gain_slot"], "gain_bi_fwd": rf["gain_bi"],
            "gain_bi_bwd": rb["gain_bi"], "gain_mix_over_slot": rf["gain_mix_over_slot"],
            "i1_gain_mix_over_slot": rf["i1_gain_mix_over_slot"],
            "asym_bi_B_minus_F": bf_bi,
            "slot_null_ms_mean": ctrl["slot_surr_ms_mean"] if ctrl else "",
            "z_ms_vs_slot_null": z_ms if z_ms is not None else "",
        })
        print(f"  {key:<25s} N={rf['n_train']:4d}/{rf['n_test']:4d} L={rf['mean_len_test']:4.2f} V={rf['vocab_size']:3d} "
              f"Slot={rf['gain_slot']:+.4f} BiF={rf['gain_bi']:+.4f} M-S={rf['gain_mix_over_slot']:+.4f} "
              f"B-F={bf_bi:+.4f} Z={z_ms}")

    print("\nRunning strict sample-size-matched control (N_train=250, N_test=150, 20x)...")
    matched_250 = {}
    for key, status, label, tr, te in configs:
        if len(tr) >= 250 and len(te) >= 150:
            res = run_matched_subsampling(tr, te, 250, 150, n_rep=20, seed=101)
            matched_250[key] = {"status": status, "label": label, **res}
            print(f"  {key:<25s} Slot={res['slot_mean']:+.4f}+/-{res['slot_sd']:.4f} "
                  f"M-S={res['ms_mean']:+.4f}+/-{res['ms_sd']:.4f} B-F={res['bf_mean']:+.4f}+/-{res['bf_sd']:.4f}")

    print("\nRunning strict length-window control (L in [3,8], N_train=140, N_test=80, 20x)...")
    len_matched = {}
    for key, status, label, tr, te in configs:
        if key in ("LinearB_Words_Kn2Py", "LinearB_Lines_Kn2Py", "LinearB_Lines_Py2Kn",
                   "UrIII_Seals_2Nippur", "UrIII_Seals_2Umma", "LinearA_Words_HT2Oth",
                   "ProtoElamite_M", "UrukIII_ProtoCuneiform", "Indus_ICIT641", "Indus_Canon229"):
            tr_l = [x for x in tr if 3 <= len(x) <= 8]
            te_l = [x for x in te if 3 <= len(x) <= 8]
            if len(tr_l) >= 140 and len(te_l) >= 80:
                res = run_matched_subsampling(tr_l, te_l, 140, 80, n_rep=20, seed=202)
                mean_l = round(float(np.mean([len(x) for x in te_l])), 2)
                len_matched[key] = {"status": status, "label": label, "n_avail_tr": len(tr_l), "n_avail_te": len(te_l), "mean_len": mean_l, **res}
                print(f"  {key:<25s} avail={len(tr_l):4d}/{len(te_l):4d} L={mean_l:4.2f} "
                      f"Slot={res['slot_mean']:+.4f} M-S={res['ms_mean']:+.4f}+/-{res['ms_sd']:.4f} B-F={res['bf_mean']:+.4f}")

    checksums = {}
    for fn in list(URLS.keys()) + [f"ur3_seals_{s}.atf" for s, _ in UR3_SITES]:
        p = os.path.join(args.datadir, fn)
        if os.path.exists(p):
            checksums[fn] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
    out_json = {
        "corpus_stats": {
            "ur3_raw_seal_blocks": corp["ur3_raw_seals"],
            "ur3_unbroken_by_site": {k: len(set(v)) for k, v in corp["ur3_by_site"].items()},
        },
        "checksums": checksums,
        "full_scale": full_results,
        "matched_N250_150": matched_250,
        "length_matched_L3to8_N140_80": len_matched,
    }
    with open(os.path.join(args.outdir, "six_script_anchored_results.json"), "w", encoding="utf-8") as f:
        json.dump(out_json, f, indent=2, ensure_ascii=False)
    with open(os.path.join(args.outdir, "six_script_anchored_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    # Plot Figure 1 (2 panels)
    plt.rcParams.update({"font.size": 9.5, "axes.titlesize": 11, "axes.labelsize": 10})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 6.0), dpi=160)

    pts = [
        ("LinearA_Words_HT2Oth", "Linear A Words\n(Undeciph. Syll.)", "#e67e22", "o", (-95, 14)),
        ("LinearB_Words_Kn2Py", "Linear B Words\n(Deciph. Greek, Kn->Py)", "#2980b9", "s", (12, 2)),
        ("LinearB_Lines_Kn2Py", "Linear B Unseg. Lines\n(Scriptio Continua)", "#1abc9c", "D", (-105, 16)),
        ("ProtoElamite_M", "Proto-Elamite M\n(~3000 BC)", "#8e44ad", "^", (10, -28)),
        ("UrukIII_ProtoCuneiform", "Uruk III Proto-Cun.\n(~3100 BC)", "#9b59b6", "v", (-32, -32)),
        ("Indus_ICIT641", "Indus ICIT-641\n(Undeciph. Seals)", "#c0392b", "*", (-102, 10)),
        ("Indus_Canon229", "Indus Canon-229", "#e74c3c", "p", (10, -8)),
        ("UrIII_Seals_2Nippur", "Ur III Sumerian Seals\n(Deciph. ->Nippur)", "#27ae60", "P", (10, -8)),
        ("UrIII_Seals_2Umma", "Ur III Sumerian Seals\n(Deciph. ->Umma)", "#1e8449", "P", (-132, -14)),
        ("UrIII_Seals_L10_2Nippur", "Ur III Seals L<=10\n(Deciph. ->Nippur)", "#52be80", "H", (10, -10)),
    ]
    for k, lbl, col, mk, (dx, dy) in pts:
        x, y = matched_250[k]["slot_mean"], matched_250[k]["ms_mean"]
        xe, ye = matched_250[k]["slot_sd"], matched_250[k]["ms_sd"]
        ax1.errorbar(x, y, xerr=xe, yerr=ye, fmt="none", ecolor=col, alpha=0.35, lw=1.2)
        ms = 12 if mk == "*" else 8.5
        ax1.scatter([x], [y], c=col, marker=mk, s=ms**2, zorder=5,
                    edgecolors="black", linewidths=0.7)
        ax1.annotate(lbl, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=8,
                     fontweight="bold" if k in ("Indus_ICIT641", "UrIII_Seals_2Umma", "UrIII_Seals_2Nippur", "LinearB_Words_Kn2Py") else "normal",
                     color="#1a1a1a")

    x1, y1 = matched_250["LinearB_Words_Kn2Py"]["slot_mean"], matched_250["LinearB_Words_Kn2Py"]["ms_mean"]
    x2, y2 = matched_250["LinearB_Lines_Kn2Py"]["slot_mean"], matched_250["LinearB_Lines_Kn2Py"]["ms_mean"]
    ax1.annotate("", xy=(x2, y2), xytext=(x1, y1),
                 arrowprops=dict(arrowstyle="->", color="#16a085", lw=1.8, ls="--"))
    ax1.text((x1 + x2) / 2 + 0.025, (y1 + y2) / 2 + 0.075, "Strip word\ndividers", fontsize=7.5, color="#16a085", ha="center")

    ax1.axhline(0, color="#aaaaaa", lw=0.8, ls=":")
    ax1.axvline(0, color="#aaaaaa", lw=0.8, ls=":")
    ax1.set_xlim(-0.22, 0.54)
    ax1.set_ylim(-0.14, 1.56)
    ax1.set_xlabel("Fixed-Slot Positional Gain vs Unigram (bits/sign)")
    ax1.set_ylabel("Net Pairwise Gain Beyond Fixed-Slot (Mix - Slot, bits/sign)")
    ax1.set_title("A. 6-Script Anchored 2D Syntax Phase Diagram (Matched N=250/150)")
    ax1.grid(True, alpha=0.25)

    order_b = [
        ("UrIII_Seals_2Nippur", "Ur III Seals (->Nippur)", "#27ae60"),
        ("UrIII_Seals_2Umma", "Ur III Seals (->Umma)", "#1e8449"),
        ("LinearB_Words_Kn2Py", "Linear B Words (Kn->Py)", "#2980b9"),
        ("LinearB_Lines_Kn2Py", "Linear B Lines (Unseg.)", "#1abc9c"),
        ("LinearA_Words_HT2Oth", "Linear A Words (HT->Oth)", "#e67e22"),
        ("ProtoElamite_M", "Proto-Elamite M-Signs", "#8e44ad"),
        ("UrukIII_ProtoCuneiform", "Uruk III Proto-Cun.", "#9b59b6"),
        ("Indus_Canon229", "Indus Canon-229", "#e74c3c"),
        ("Indus_ICIT641", "Indus ICIT-641", "#c0392b"),
    ]
    y_pos = np.arange(len(order_b))
    vals_bf = [full_results[k]["asym_bi_B_minus_F"] for k, _, _ in order_b]
    cols_b = [c for _, _, c in order_b]
    lbls_b = [l for _, l, _ in order_b]
    bars = ax2.barh(y_pos, vals_bf, color=cols_b, alpha=0.88, edgecolor="black", linewidth=0.6)
    ax2.axvline(0, color="black", lw=1.0)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(lbls_b, fontsize=8.5)
    ax2.set_xlabel("Directional Asymmetry: Backward - Forward Bigram Gain (bits/sign)")
    ax2.set_title("B. Right-Anchored Asymmetry Unique to Indus Seals")
    ax2.grid(True, axis="x", alpha=0.25)
    for bar, v in zip(bars, vals_bf):
        ha = "left" if v >= 0 else "right"
        off = 0.004 if v >= 0 else -0.004
        ax2.text(v + off, bar.get_y() + bar.get_height() / 2, f"{v:+.3f}", va="center", ha=ha, fontsize=8, fontweight="bold")
    ax2.set_xlim(-0.115, 0.135)

    plt.tight_layout()
    plt.savefig(os.path.join(args.outdir, "fig1_six_script_anchored_phase.png"), dpi=160)
    plt.close()
    print("\nSaved six_script_anchored_results.json, summary.csv, and fig1_six_script_anchored_phase.png")


if __name__ == "__main__":
    main()
