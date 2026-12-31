#!/usr/bin/env python3
"""
Experiment 3 (Clean Parity with adbb):
Clamping the Indus Quadrant with Real 5,000-Year-Old Non-Linguistic Archaic
Numerals, Short Deciphered Sumerian Seals (L in [3,6]/[3,7]), Positional
Entropy Profiles, Held-Out Directional Edge Profiles, and Progressive Top-K
Final-Sign Ablation on Indus.
"""
import collections, csv, hashlib, json, math, os, random, re, urllib.parse, urllib.request
import numpy as np

UR3_SITES = [
    ("umma", "Umma (mod. Tell Jokha)"),
    ("girsu", "Girsu (mod. Tello)"),
    ("drehem", "Puzriš-Dagan (mod. Drehem)"),
    ("nippur", "Nippur (mod. Nuffar)"),
    ("ur", "Ur (mod. Tell Muqayyar)"),
]

def ensure_ur3(datadir=".local-data"):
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

# Exact eval_steelman_jm from adbb (100% parity!)
def eval_steelman_jm(train_seqs, test_seqs, vocab_set, direction="forward"):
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
                k5 = ("FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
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
                k5 = ("FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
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
        ce = collections.defaultdict(float); ce1 = collections.defaultdict(float)
        n = n1 = 0
        for seq in seqs:
            L = len(seq)
            for i, s in enumerate(seq):
                pu = (uni[s] + a_u) / (tot + a_u * V_eff)
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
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
                    if i >= 1: ce1[k] += v
                n += 1
                if i >= 1: n1 += 1
        return {
            "n_train": len(tr_all), "n_test": len(te_all), "mean_len": round(n / max(1, len(te_all)), 2),
            "V": V_eff,
            "H_uni": round(ce["uni"] / n, 4), "H_slot": round(ce["slot"] / n, 4),
            "H_bi": round(ce["bi"] / n, 4), "H_mix": round(ce["mix"] / n, 4),
            "gain_slot": round((ce["uni"] - ce["slot"]) / n, 4),
            "gain_bi": round((ce["uni"] - ce["bi"]) / n, 4),
            "gain_ms": round((ce["slot"] - ce["mix"]) / n, 4),
            "i1_gain_ms": round((ce1["slot"] - ce1["mix"]) / max(1, n1), 4),
        }

    c_tr = count_all(tr_sub)
    best_a = min([0.1, 0.25, 0.5, 1.0], key=lambda a: eval_slot_only(c_tr, va_sub, a, 0.0, 0.0, 0.0))
    slot_grid = [(we, w5, w3) for we in [0.0, 0.2, 0.4, 0.6] for w5 in [0.0, 0.2, 0.4, 0.6] for w3 in [0.0, 0.2, 0.4, 0.6] if we + w5 + w3 <= 0.901]
    best_sw = min(slot_grid, key=lambda w: eval_slot_only(c_tr, va_sub, best_a, *w))
    best_wb = min([0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85], key=lambda wb: eval_full(c_tr, va_sub, best_a, best_sw, wb, 0.5)["H_bi"])
    best_wm = min([0.2, 0.4, 0.5, 0.6, 0.7, 0.8], key=lambda wm: eval_full(c_tr, va_sub, best_a, best_sw, best_wb, wm)["H_mix"])
    return eval_full(count_all(tr_all), te_all, best_a, best_sw, best_wb, best_wm)

def make_slot_surr(seqs, rng):
    by_slot = collections.defaultdict(list)
    for seq in seqs:
        L = len(seq)
        for i, s in enumerate(seq): by_slot[(i, L)].append(s)
    for k in by_slot: rng.shuffle(by_slot[k])
    ptrs = collections.Counter()
    out = []
    for seq in seqs:
        L = len(seq)
        row = []
        for i in range(L):
            k = (i, L); row.append(by_slot[k][ptrs[k]]); ptrs[k] += 1
        out.append(tuple(row))
    return out

def eval_with_null(tr, te, n_null=30, seed=42):
    vset = set(s for w in tr + te for s in w)
    fwd = eval_steelman_jm(tr, te, vset, "forward")
    bwd = eval_steelman_jm(tr, te, vset, "backward")
    rng = random.Random(seed)
    null_ms = [eval_steelman_jm(make_slot_surr(tr, rng), make_slot_surr(te, rng), vset)["gain_ms"] for _ in range(n_null)]
    nm, nsd = float(np.mean(null_ms)), max(1e-6, float(np.std(null_ms)))
    return {
        **fwd,
        "bwd_bi": bwd["gain_bi"], "bwd_ms": bwd["gain_ms"],
        "asym_bi": round(bwd["gain_bi"] - fwd["gain_bi"], 4),
        "asym_ms": round(bwd["gain_ms"] - fwd["gain_ms"], 4),
        "null_ms_mean": round(nm, 4), "null_ms_sd": round(nsd, 4),
        "z_ms": round((fwd["gain_ms"] - nm) / nsd, 2),
    }

def matched_eval(tr_all, te_all, n_tr=120, n_te=75, n_rep=20, seed=42):
    rng = random.Random(seed)
    sl, ms, asym = [], [], []
    for _ in range(n_rep):
        tr = rng.sample(tr_all, min(n_tr, len(tr_all)))
        te_p = [w for w in te_all if w not in set(tr)]
        if len(te_p) < min(n_te, 25): continue
        te = rng.sample(te_p, min(n_te, len(te_p)))
        vset = set(s for w in tr + te for s in w)
        f = eval_steelman_jm(tr, te, vset, "forward")
        b = eval_steelman_jm(tr, te, vset, "backward")
        sl.append(f["gain_slot"]); ms.append(f["gain_ms"]); asym.append(b["gain_bi"] - f["gain_bi"])
    return {
        "slot_m": round(float(np.mean(sl)), 4), "slot_sd": round(float(np.std(sl)), 4),
        "ms_m": round(float(np.mean(ms)), 4), "ms_sd": round(float(np.std(ms)), 4),
        "asym_m": round(float(np.mean(asym)), 4), "asym_sd": round(float(np.std(asym)), 4),
    }

# ---------------- Exact Loaders ----------------
def load_indus_exact():
    xmap = {}
    with open(".local-data/indus_xlits.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            src = r.get("sign", "").strip().zfill(3)
            can = r.get("canonical", "").strip()
            if src and can: xmap[src] = can.zfill(3) if can.isdigit() else can
    tr_raw, te_raw, tr_c, te_c = [], [], [], []
    with open(".local-data/indus_inscriptions.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["complete"].strip() != "Y": continue
            s = re.findall(r"\d{3}", r["text"].strip())
            if len(s) < 2 or "000" in s: continue
            seq = tuple(reversed(s))
            seq_c = tuple(xmap.get(x, x) for x in seq)
            if r["site"].strip() == "Mohenjo-daro":
                te_raw.append(seq); te_c.append(seq_c)
            else:
                tr_raw.append(seq); tr_c.append(seq_c)
    def dedup(a, b):
        au = sorted(set(a)); aset = set(au)
        bu = sorted(set(x for x in b if x not in aset))
        return au, bu
    return dedup(tr_raw, te_raw), dedup(tr_c, te_c)

def load_archaic_numerals(path, mode="pe"):
    txt = open(path, encoding="utf-8", errors="replace").read()
    tabs = [t for t in re.split(r"(?=^&P\d+)", txt, flags=re.M) if t.startswith("&P")]
    tr_t, te_t, tr_u, te_u = [], [], [], []
    for t in tabs:
        if mode == "uruk" and (">>Q" in t or "CDLI Lexical" in t): continue
        pid = re.match(r"^&(P\d+)", t).group(1)
        bkt = int(hashlib.sha256(pid.encode()).hexdigest()[:8], 16) % 2
        for ln in t.splitlines():
            m = re.match(r"^\d+[a-zA-Z0-9\.]*['\"]*\.\s*(.*)$", ln.strip())
            if not m: continue
            body = m.group(1)
            q = body.rsplit(",", 1)[1] if (mode == "pe" and "," in body) else (body.split(",", 1)[0] if "," in body else body)
            qc = re.sub(r"\|[^|]*\|", "", q)
            if re.search(r"\bn\(|\[|\.\.\.|[?#]", qc): continue
            pairs = re.findall(r"(\d+)\((N[A-Za-z0-9~@_]+)\)", qc)
            if len(pairs) >= 2:
                tok_seq = tuple(f"{c}({s})" for c, s in pairs)
                unit_seq = tuple(s for _, s in pairs)
                if bkt == 0:
                    tr_t.append(tok_seq); tr_u.append(unit_seq)
                else:
                    te_t.append(tok_seq); te_u.append(unit_seq)
    tr_tu = sorted(set(tr_t)); tr_ts = set(tr_tu)
    te_tu = sorted(set(x for x in te_t if x not in tr_ts))
    return tr_tu, te_tu

def tokenize_sumerian_signs(full_text: str):
    toks, buf, in_pipe = [], [], False
    for ch in full_text:
        if ch == "|":
            in_pipe = not in_pipe; buf.append(ch)
        elif not in_pipe and ch in " \t\n\r-":
            if buf:
                toks.append("".join(buf)); buf = []
        else:
            buf.append(ch)
    if buf: toks.append("".join(buf))
    return [t for t in toks if t and t != "..."]

def load_ur3_5city_seals():
    by_site = collections.defaultdict(list)
    for slug, _ in UR3_SITES:
        txt = open(f".local-data/ur3_seals_{slug}.atf", encoding="utf-8", errors="replace").read()
        for blk in re.split(r"(?m)^&P", txt)[1:]:
            for sb in re.split(r"(?m)^@seal\b[^\n]*", blk)[1:]:
                sb = re.split(r"(?m)^@(?!column\b)", sb)[0]
                if re.search(r"^\$.*(broken|missing|destroyed|blank|uninscribed|erased)", sb, re.M | re.I): continue
                if "[" in sb or "]" in sb or "..." in sb: continue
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
                    by_site[slug].append(tuple(toks))
    tr_all = sorted(set(w for s, ws in by_site.items() if s != "nippur" for w in ws))
    te_all = sorted(set(w for w in by_site["nippur"] if w not in set(tr_all)))
    all_u = sorted(set(w for ws in by_site.values() for w in ws))
    return tr_all, te_all, all_u

def load_linear_b():
    raw = open(".local-data/LinearBInscriptions.js", "r", encoding="utf-8").read()
    start = raw.index("var inscriptions = new Map(") + len("var inscriptions = new Map(")
    s = raw[start:]
    s = re.sub(r"\\U([0-9a-fA-F]{8})", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r",\s*([\]\}])", r"\1", s)
    data, _ = json.JSONDecoder().raw_decode(s.lstrip())
    mp = collections.defaultdict(collections.Counter)
    for _, obj in data:
        for w, tw in zip(obj.get("words", []), obj.get("transliteratedWords", [])):
            chs = [c for c in w if 0x10000 <= ord(c) <= 0x1005F]
            parts = [p.strip().lower() for p in re.split(r"[-\s]+", tw) if p.strip()]
            if len(chs) == len(parts) and chs:
                for c, p in zip(chs, parts):
                    if re.match(r"^[a-z]{1,3}[0-9]?$", p): mp[c][p] += 1
    umap = {c: cnt.most_common(1)[0][0] for c, cnt in mp.items()}
    kn, py = [], []
    for _, obj in data:
        site = obj.get("site", "")
        for w in obj.get("words", []):
            ws = w.strip()
            chs = [c for c in ws if 0x10000 <= ord(c) <= 0x1005F]
            if len(chs) >= 2 and len(chs) == len(ws) and all(c in umap for c in chs):
                seq = tuple(umap[c] for c in chs)
                if "Knossos" in site: kn.append(seq)
                elif "Pylos" in site: py.append(seq)
    kn_u = sorted(set(kn)); ks = set(kn_u)
    py_u = sorted(set(w for w in py if w not in ks))
    return kn_u, py_u

# ---------------- Part 3B & 3C: Positional Entropy, Held-Out Directional Edges & Top-K Ablation ----------------
def positional_entropy_profile(seqs):
    sub = [w for w in seqs if len(w) >= 4]
    def H_c(cnt):
        tot = sum(cnt.values())
        return -sum((c / tot) * math.log2(c / tot) for c in cnt.values()) if tot else 0.0
    pos = {k: collections.Counter() for k in ["START", "SECOND", "PENULT", "FINAL"]}
    for w in sub:
        pos["START"][w[0]] += 1; pos["SECOND"][w[1]] += 1
        pos["PENULT"][w[-2]] += 1; pos["FINAL"][w[-1]] += 1
    return {
        "N_Lge4": len(sub),
        "H_START": round(H_c(pos["START"]), 4),
        "H_SECOND": round(H_c(pos["SECOND"]), 4),
        "H_PENULT": round(H_c(pos["PENULT"]), 4),
        "H_FINAL": round(H_c(pos["FINAL"]), 4),
        "START_minus_FINAL": round(H_c(pos["START"]) - H_c(pos["FINAL"]), 4),
        "top5_final": pos["FINAL"].most_common(5),
        "top5_start": pos["START"].most_common(5),
    }

def heldout_edge_asymmetry(tr, te):
    vset = set(s for w in tr + te for s in w)
    V = len(vset)
    uni = collections.Counter(); tot = 0
    fbi = collections.defaultdict(collections.Counter); fbit = collections.Counter()
    bbi = collections.defaultdict(collections.Counter); bbit = collections.Counter()
    for w in tr:
        for i, s in enumerate(w):
            uni[s] += 1; tot += 1
            if i > 0:
                fbi[w[i - 1]][s] += 1; fbit[w[i - 1]] += 1
                bbi[s][w[i - 1]] += 1; bbit[s] += 1
    zones = {"LEFT_edge": [[], []], "INNER": [[], []], "RIGHT_edge": [[], []]}
    for w in te:
        L = len(w)
        if L < 4: continue
        for i in range(1, L):
            a, b = w[i - 1], w[i]
            pu_b = (uni[b] + 0.5) / (tot + 0.5 * V)
            pu_a = (uni[a] + 0.5) / (tot + 0.5 * V)
            pf = 0.65 * (fbi[a][b] / fbit[a] if fbit[a] else pu_b) + 0.35 * pu_b
            pb = 0.65 * (bbi[b][a] / bbit[b] if bbit[b] else pu_a) + 0.35 * pu_a
            gf = -math.log2(pu_b) - (-math.log2(pf))
            gb = -math.log2(pu_a) - (-math.log2(pb))
            z = "LEFT_edge" if i == 1 else ("RIGHT_edge" if i == L - 1 else "INNER")
            zones[z][0].append(gf); zones[z][1].append(gb)
    return {
        z: {
            "fwd_gain": round(float(np.mean(v[0])), 4),
            "bwd_gain": round(float(np.mean(v[1])), 4),
            "bwd_minus_fwd": round(float(np.mean(v[1]) - np.mean(v[0])), 4),
            "n_edges": len(v[0]),
        } for z, v in zones.items()
    }

def progressive_final_ablation(tr_ind, te_ind):
    final_cnt = collections.Counter(w[-1] for w in tr_ind)
    top_f = [s for s, _ in final_cnt.most_common(25)]
    rows = []
    for K in [0, 1, 2, 3, 5, 10, 15, 20]:
        ban = set(top_f[:K])
        tr_f = [tuple(s for s in w if s not in ban) for w in tr_ind]
        te_f = [tuple(s for s in w if s not in ban) for w in te_ind]
        tr_f = sorted(set(w for w in tr_f if len(w) >= 2))
        trs = set(tr_f)
        te_f = sorted(set(w for w in te_f if len(w) >= 2 and w not in trs))
        vset = set(s for w in tr_f + te_f for s in w)
        f = eval_steelman_jm(tr_f, te_f, vset, "forward")
        b = eval_steelman_jm(tr_f, te_f, vset, "backward")
        rows.append({
            "K": K, "removed": top_f[:K], "n_tr": len(tr_f), "n_te": len(te_f),
            "slot": f["gain_slot"], "fwd_bi": f["gain_bi"], "bwd_bi": b["gain_bi"],
            "asym_bi": round(b["gain_bi"] - f["gain_bi"], 4),
            "fwd_ms": f["gain_ms"], "bwd_ms": b["gain_ms"],
            "asym_ms": round(b["gain_ms"] - f["gain_ms"], 4),
        })
    return rows

def main():
    ensure_ur3()
    (ind_tr, ind_te), (indc_tr, indc_te) = load_indus_exact()
    pe_ntr, pe_nte = load_archaic_numerals(".local-data/proto_elamite.atf", "pe")
    u3_ntr, u3_nte = load_archaic_numerals(".local-data/uruk3_admin.atf", "uruk")
    ur3_tr, ur3_te, ur3_all = load_ur3_5city_seals()
    lb_kn, lb_py = load_linear_b()

    # Short Ur III seals (L in [3, 7] and L in [3, 6])
    ur3_short7 = [w for w in ur3_all if 3 <= len(w) <= 7]
    rng_s = random.Random(42); rng_s.shuffle(ur3_short7)
    ur3_s7_tr, ur3_s7_te = ur3_short7[:int(0.6*len(ur3_short7))], ur3_short7[int(0.6*len(ur3_short7)):]
    ur3_s7_xtr = [w for w in ur3_tr if 3 <= len(w) <= 7]
    ur3_s7_xte = [w for w in ur3_te if 3 <= len(w) <= 7]

    print("=== PART 3A: Clamping the Indus Quadrant (Exact adbb eval_steelman_jm + 30x Slot Null) ===")
    specs = [
        ("NONLING: Proto-Elamite Numeral Tokens (Unseen)", pe_ntr, pe_nte),
        ("NONLING: Uruk III Numeral Tokens (Unseen)", u3_ntr, u3_nte),
        ("INDUS: ICIT-641 Full (-> Mohenjo-daro)", ind_tr, ind_te),
        ("INDUS: Canon-229 Full (-> Mohenjo-daro)", indc_tr, indc_te),
        ("INDUS: ICIT-641 L in [3,7] (-> MohD)", [w for w in ind_tr if 3<=len(w)<=7], [w for w in ind_te if 3<=len(w)<=7]),
        ("DECIPH-SHORT: Ur III Seals L in [3,7] (Cross-City)", ur3_s7_xtr, ur3_s7_xte),
        ("DECIPH-SHORT: Ur III Seals L in [3,7] (60/40)", ur3_s7_tr, ur3_s7_te),
        ("DECIPH-FULL: Ur III Seals All (-> Nippur)", ur3_tr, ur3_te),
        ("DECIPH-SYLL: Linear B Knossos -> Pylos", lb_kn, lb_py),
    ]
    res_3a = {}
    for label, tr, te in specs:
        r = eval_with_null(tr, te, n_null=30, seed=42)
        res_3a[label] = r
        print(f"  {label:52s} | N={r['n_train']:4d}/{r['n_test']:4d} L={r['mean_len']:.2f} V={r['V']:3d} | Slot={r['gain_slot']:+.4f} | Mix-Slot={r['gain_ms']:+.4f} (Z={r['z_ms']:+6.1f}) | Asym(B-F)={r['asym_bi']:+.4f}")

    print("\n--- STRICT LENGTH & SAMPLE-SIZE MATCHED (L in [3,7], N_tr=120, N_te=75, 20x) ---")
    matched_37 = {}
    for label, tr, te in [
        ("NONLING: PE Numerals L[3,7]", [w for w in pe_ntr if 3<=len(w)<=7], [w for w in pe_nte if 3<=len(w)<=7]),
        ("NONLING: Uruk3 Numerals L[3,7]", [w for w in u3_ntr if 3<=len(w)<=7], [w for w in u3_nte if 3<=len(w)<=7]),
        ("INDUS: ICIT-641 L[3,7]", [w for w in ind_tr if 3<=len(w)<=7], [w for w in ind_te if 3<=len(w)<=7]),
        ("INDUS: Canon-229 L[3,7]", [w for w in indc_tr if 3<=len(w)<=7], [w for w in indc_te if 3<=len(w)<=7]),
        ("DECIPH: Ur III Seals L[3,7]", ur3_s7_tr, ur3_s7_te),
        ("DECIPH: Linear B Words L[3,7]", [w for w in lb_kn if 3<=len(w)<=7], [w for w in lb_py if 3<=len(w)<=7]),
    ]:
        mm = matched_eval(tr, te, n_tr=min(120, len(tr)), n_te=min(75, len(te)), n_rep=20, seed=42)
        matched_37[label] = mm
        print(f"  {label:34s} (N={len(tr):4d}/{len(te):4d}) | Slot={mm['slot_m']:+.4f}±{mm['slot_sd']:.4f} | Mix-Slot={mm['ms_m']:+.4f}±{mm['ms_sd']:.4f} | Asym={mm['asym_m']:+.4f}±{mm['asym_sd']:.4f}")

    print("\n=== PART 3B: Positional Entropy Profiles & Held-Out Directional Edge Asymmetry ===")
    res_3b_prof, res_3b_edge = {}, {}
    for label, tr, te in [
        ("INDUS_ICIT641", ind_tr, ind_te),
        ("INDUS_CANON229", indc_tr, indc_te),
        ("NONLING_PE_NUM", pe_ntr, pe_nte),
        ("NONLING_U3_NUM", u3_ntr, u3_nte),
        ("DECIPH_UR3_SEALS", ur3_tr, ur3_te),
        ("DECIPH_LINEAR_B", lb_kn, lb_py),
    ]:
        p = positional_entropy_profile(tr + te)
        e = heldout_edge_asymmetry(tr, te)
        res_3b_prof[label] = p; res_3b_edge[label] = e
        print(f"  [{label:16s}] H: START={p['H_START']:.3f} -> 2ND={p['H_SECOND']:.3f} -> PEN={p['H_PENULT']:.3f} -> FIN={p['H_FINAL']:.3f} (S-F={p['START_minus_FINAL']:+.3f})")
        print(f"    Held-out B-F: LEFT={e['LEFT_edge']['bwd_minus_fwd']:+.4f} | INNER={e['INNER']['bwd_minus_fwd']:+.4f} | RIGHT={e['RIGHT_edge']['bwd_minus_fwd']:+.4f}")

    print("\n=== PART 3C: Progressive Top-K Final-Sign Ablation on Indus (Exact ICIT-641) ===")
    abl = progressive_final_ablation(ind_tr, ind_te)
    for row in abl:
        print(f"  Remove Top-{row['K']:2d} finals (te={row['n_te']:4d}) | Slot={row['slot']:+.4f} | Fwd_Bi={row['fwd_bi']:+.4f} | Bwd_Bi={row['bwd_bi']:+.4f} | Asym_Bi={row['asym_bi']:+.4f} | Asym_MS={row['asym_ms']:+.4f} | top={row['removed'][-3:]}")

    out = {
        "part_3a_phase_clamp": res_3a,
        "part_3a_matched_L37": matched_37,
        "part_3b_positional_profiles": res_3b_prof,
        "part_3b_heldout_edges": res_3b_edge,
        "part_3c_indus_final_ablation": abl,
    }
    with open(".local-data/exp3_clean_results.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    print("\nSaved .local-data/exp3_clean_results.json")

if __name__ == "__main__":
    main()
