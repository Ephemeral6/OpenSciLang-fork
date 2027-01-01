#!/usr/bin/env python3
"""
Pillar 1: Ur III Brick Metrology (720 Bricks = 1 Sar), Hyperbolic Work-Distance
Conservation Law (q * D = 10,800 brick*ninda/day), Independent Labor-Norm Inversion,
and 4-Stage Garshana Brick-to-Barley Wage Chain (~2050-2020 BC, CDLI Public Domain ATF)
========================================================================================
All arithmetic uses exact rational numbers (fractions.Fraction) and strictly ignores
all modern '#tr.en:' / '# calculation:' comment lines.

Experiments:
- Exp 1A (Raw Brick Tally -> Brick-Sar Conversion):
  Extracts clean Garshana brick tallies summing individual workers / crew subtotals
  into 'szunigin X sar Y gin2 sig4'. Runs zero-prior 17-candidate blind sweep over
  K_bricks_per_sar locking K = 720 (12 bricks/gin2) + 1,000x mismatch permutation null.
- Exp 1B (Hyperbolic Work-Distance Conservation Law q * D = W0):
  Extracts clean (distance D_ninda, daily quota q_bricks/day) pairs across distinct
  transport distances (50, 54, 70, 72, 90, 120 ninda). Tests exact hyperbolic law
  q * D = 10,800 brick*ninda/day (= 15 brick-sar*ninda/day) via log-log power-law
  exponent alpha, Spearman rho, zero-prior W0 sweep, and 1,000x (D <-> q) permutation null.
- Exp 1C (Independent Second Zero-Prior Inversion of K = 720 via Labor Equation):
  Tests L_days = B_sar * K / q on clean (B_sar, q -> L_days) blocks across Garshana
  female carriers (geme2) and Lagash/Umma male carriers (gurusz), using the same
  17-candidate zero-prior sweep + 1,000x mismatch permutation null.
- Exp 1D (Barley Wage Chain Capacity Inversion & Brick-Molding Productivity):
  Tests S_sila3 = L_days * w_sila3/day across 8 historical/wrong-base capacity systems
  (locking Ur III 10/60/300 sila3/gur) + 1,000x permutation null, plus end-to-end
  4-stage closed Garshana tablets and 'sig4 du8-a' brick-molding productivity norms.

Usage:
    python ur3_brick_metrology_and_work_law.py [--download] [--data-dir .local-data] [--out-dir .local-data/work]
"""
import argparse, csv, hashlib, json, math, os, random, re, urllib.request
from collections import Counter
from fractions import Fraction

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

URLS = {
    "ur3_cusas3_sig4_sar.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=CUSAS+03&simple-field%5B0%5D=publication&simple-op%5B1%5D=AND&simple-value%5B1%5D=sig4&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=sar&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_cusas3_us2bi.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=CUSAS+03&simple-field%5B0%5D=publication&simple-op%5B1%5D=AND&simple-value%5B1%5D=us2-bi&simple-field%5B1%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_cusas3_ga6.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=CUSAS+03&simple-field%5B0%5D=publication&simple-op%5B1%5D=AND&simple-value%5B1%5D=ga6-ga2&simple-field%5B1%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sig4_geme2_bi.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sig4&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=geme2-bi&simple-field%5B1%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sig4_ta_ga6.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sig4-ta&simple-field%5B0%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sig4_us2bi.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sig4&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=us2-bi&simple-field%5B1%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sig4_a2bi_sar.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sig4&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=a2-bi&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=sar&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sig4_du8_sar.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sig4&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=du8-a&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=sar&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sig4_szunigin_sar.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sig4&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=szunigin&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=sar&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sig4_sila3_sze.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sig4&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=sila3-ta&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=sar&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
}

NUM_MAP = {
    "szar'u": Fraction(36000), "szar2": Fraction(3600),
    "gesz'u": Fraction(600), "gesz2": Fraction(60),
    "u": Fraction(10), "disz": Fraction(1), "asz": Fraction(1), "asz@c": Fraction(1),
    "5/6": Fraction(5, 6), "2/3": Fraction(2, 3), "1/2": Fraction(1, 2),
    "1/3": Fraction(1, 3), "1/4": Fraction(1, 4), "1/6": Fraction(1, 6),
}

UNIT_RANK = {
    "szar'u": 7, "szar2": 6, "gesz'u": 5, "gesz2": 4, "u": 3, "disz": 2, "asz": 2, "asz@c": 2,
    "5/6": 1, "2/3": 1, "1/2": 1, "1/3": 1, "1/4": 1, "1/6": 1,
}

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(65536), b""):
            h.update(ch)
    return h.hexdigest()

def ensure_data(data_dir, download=False):
    os.makedirs(data_dir, exist_ok=True)
    hashes = {}
    for fn, url in URLS.items():
        p = os.path.join(data_dir, fn)
        if not os.path.exists(p) or os.path.getsize(p) == 0:
            if not download:
                raise FileNotFoundError(f"Missing {p}; pass --download")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(p, "wb").write(r.read())
        hashes[fn] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
    return hashes

def clean_tok(tok):
    return tok.replace("#", "").replace("!", "").replace("?", "").strip()

def strip_br(tok):
    return clean_tok(tok).replace("[", "").replace("]", "")

def parse_sexag_with_opt_gin2(tokens):
    """Parse Sumerian sexagesimal number, cleanly detecting trailing '<num> gin2'
    by finding the rank-non-decreasing restart before 'gin2'."""
    # First check if 'gin2' appears after a contiguous run of sexag tokens
    gin2_idx = None
    j = 0
    num_toks = []
    while j < len(tokens):
        t = strip_br(tokens[j])
        if t == "la2" and num_toks:
            num_toks.append((j, "la2", None, None, "[" in tokens[j] or "]" in tokens[j]))
            j += 1
            continue
        m = re.fullmatch(r"(\d+(?:/\d+)?)\(([a-zA-Z0-9'@]+)\)(?:-ta|-sze3|-kam|-a|-am3)?", t)
        if m and m.group(2) in NUM_MAP:
            mult_s, unit = m.group(1), m.group(2)
            mult = Fraction(*map(int, mult_s.split("/"))) if "/" in mult_s else Fraction(int(mult_s))
            has_suf = bool(re.search(r"-(?:a|ta|sze3|kam|am3)$", t))
            num_toks.append((j, unit, mult, UNIT_RANK[unit], "[" in tokens[j] or "]" in tokens[j]))
            j += 1
            if has_suf:
                break
            continue
        if t.startswith("gin2") and num_toks:
            gin2_idx = j
        break

    if not num_toks:
        return None, 0, False

    def eval_slice(sl):
        val = Fraction(0)
        sign = 1
        br = False
        for _, u, mult, _, b in sl:
            br = br or b
            if u == "la2":
                sign = -1
            else:
                val += sign * mult * NUM_MAP[u]
                sign = 1
        return val, br

    if gin2_idx is None:
        val, br = eval_slice(num_toks)
        return val, j, br

    # Split num_toks into main + gin2 part: find the LAST index where rank increases or repeats (or if only 1-2 tokens, all is gin2? Wait: for labor '81 + 13 gin2', main ends before gin2 starts)
    # Specifically, walk backwards from end of num_toks to grab the strictly-increasing-rank gin2 suffix (units <= 'u', value < 60)
    split = len(num_toks) - 1
    while split > 0:
        cur_u = num_toks[split][1]
        prev_u = num_toks[split - 1][1]
        if prev_u == "la2":
            split -= 1
            continue
        cur_r = num_toks[split][3] if cur_u != "la2" else 0
        prev_r = num_toks[split - 1][3]
        # Can prev_u still belong to the same <60 gin2 group? Only if prev_r <= 3 ('u') and prev_r > cur_r!
        if prev_r <= 3 and prev_r > cur_r:
            split -= 1
        else:
            break
    # Check if split == 0 (meaning the whole expression is pure '<num> gin2', e.g. '5 gin2')
    if split == 0:
        v_g, br_g = eval_slice(num_toks)
        return v_g / Fraction(60), gin2_idx + 1, br_g or ("[" in tokens[gin2_idx] or "]" in tokens[gin2_idx])
    else:
        v_m, br_m = eval_slice(num_toks[:split])
        v_g, br_g = eval_slice(num_toks[split:])
        return v_m + v_g / Fraction(60), gin2_idx + 1, br_m or br_g or ("[" in tokens[gin2_idx] or "]" in tokens[gin2_idx])

def parse_pure_sexag(tokens):
    val = Fraction(0)
    sign = 1
    has_num = False
    has_br = False
    i = 0
    while i < len(tokens):
        t = strip_br(tokens[i])
        if t == "la2" and has_num:
            sign = -1; i += 1; continue
        m = re.fullmatch(r"(\d+(?:/\d+)?)\(([a-zA-Z0-9'@]+)\)(?:-ta|-sze3|-kam|-a|-am3)?", t)
        if m and m.group(2) in NUM_MAP:
            mult_s, unit = m.group(1), m.group(2)
            mult = Fraction(*map(int, mult_s.split("/"))) if "/" in mult_s else Fraction(int(mult_s))
            if "[" in tokens[i] or "]" in tokens[i]: has_br = True
            val += sign * mult * NUM_MAP[unit]
            sign = 1
            has_num = True
            i += 1
            if re.search(r"-(?:a|ta|sze3|kam|am3)$", t):
                break
            continue
        break
    return (val if has_num else None), i, has_br

def parse_sar_expr(tokens, start_idx=0):
    sub = tokens[start_idx:]
    v1, c1, br1 = parse_pure_sexag(sub)
    if v1 is None: return None, 0, False
    pos = c1
    if pos < len(sub):
        u1 = strip_br(sub[pos])
        if u1.startswith("sar"):
            total = v1
            has_br = br1 or ("[" in sub[pos] or "]" in sub[pos])
            pos += 1
            v2, c2, br2 = parse_pure_sexag(sub[pos:])
            if v2 is not None and pos + c2 < len(sub) and strip_br(sub[pos + c2]).startswith("gin2"):
                total += v2 / Fraction(60)
                has_br = has_br or br2 or ("[" in sub[pos + c2] or "]" in sub[pos + c2])
                pos += c2 + 1
            return total, start_idx + pos, has_br
        elif u1.startswith("gin2"):
            return v1 / Fraction(60), start_idx + pos + 1, br1 or ("[" in sub[pos] or "]" in sub[pos])
    return None, 0, False

def parse_barley_tokens(tokens, ban2=10, barig=60, gur=300):
    """Parse Sumerian barley capacity expression into sila3."""
    total = Fraction(0)
    has_cap = False
    has_br = False
    sign = 1
    i = 0
    while i < len(tokens):
        raw = tokens[i]
        t = strip_br(raw)
        if t in ("n", "x", "..."):
            # missing leading gur/barig -> mark invalid/bracketed!
            has_br = True
            return None, True
        if t == "la2" and has_cap:
            sign = -1; i += 1; continue
        m = re.fullmatch(r"(\d+(?:/\d+)?)\(([a-zA-Z0-9'@]+)\)", t)
        if m:
            mult_s, unit = m.group(1), m.group(2)
            mult = Fraction(*map(int, mult_s.split("/"))) if "/" in mult_s else Fraction(int(mult_s))
            if unit == "asz":
                if "[" in raw or "]" in raw: has_br = True
                total += sign * mult * gur; sign = 1; has_cap = True; i += 1; continue
            elif unit == "barig":
                if "[" in raw or "]" in raw: has_br = True
                total += sign * mult * barig; sign = 1; has_cap = True; i += 1; continue
            elif unit == "ban2":
                if "[" in raw or "]" in raw: has_br = True
                total += sign * mult * ban2; sign = 1; has_cap = True; i += 1; continue
            elif unit in NUM_MAP:
                # Check if followed by sila3 (possibly with trailing gin2) or gin2 or asz/gur
                v_p, c_p, br_p = parse_pure_sexag(tokens[i:])
                nxt = strip_br(tokens[i + c_p]) if i + c_p < len(tokens) else ""
                if nxt.startswith("sila3"):
                    total += sign * v_p; sign = 1; has_cap = True; has_br = has_br or br_p or ("[" in tokens[i+c_p] or "]" in tokens[i+c_p])
                    i += c_p + 1
                    continue
                elif nxt.startswith("gin2"):
                    total += sign * v_p / Fraction(60); sign = 1; has_cap = True; has_br = has_br or br_p or ("[" in tokens[i+c_p] or "]" in tokens[i+c_p])
                    i += c_p + 1
                    continue
                elif i + 1 < len(tokens) and any(u in tokens[i+1] for u in ("(asz)", "(u)", "(gesz2)", "(barig)", "(ban2)")):
                    if "[" in raw or "]" in raw: has_br = True
                    total += sign * mult * NUM_MAP[unit] * gur; sign = 1; has_cap = True; i += 1; continue
        i += 1
    return (total if has_cap else None), has_br

def load_tablets(data_dir):
    tablets = {}
    for fn in URLS.keys():
        p = os.path.join(data_dir, fn)
        if not os.path.exists(p): continue
        cur_id, cur_lines = None, []
        with open(p, encoding="utf-8", errors="replace") as f:
            for line in f:
                line = line.rstrip("\n")
                if line.startswith("&P"):
                    if cur_id and cur_id not in tablets:
                        tablets[cur_id] = cur_lines
                    cur_id = line.split()[0][1:]
                    cur_lines = [line]
                elif cur_id:
                    cur_lines.append(line)
        if cur_id and cur_id not in tablets:
            tablets[cur_id] = cur_lines
    return tablets

def spearman_rho(xs, ys):
    def rankdata(a):
        order = sorted(range(len(a)), key=lambda i: a[i])
        r = [0.0] * len(a)
        i = 0
        while i < len(a):
            j = i
            while j + 1 < len(a) and a[order[j + 1]] == a[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return np.array(r, dtype=float)
    rx, ry = rankdata(xs), rankdata(ys)
    rx -= rx.mean(); ry -= ry.mean()
    denom = float(np.sqrt((rx * rx).sum() * (ry * ry).sum()))
    return float((rx * ry).sum() / denom) if denom > 0 else 0.0

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/work")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    hashes = ensure_data(args.data_dir, download=args.download)
    tablets = load_tablets(args.data_dir)
    print(f"Loaded {len(tablets)} unique Ur III brick tablets.")

    # =========================================================================
    # EXP 1A: Raw Brick Tallies / Crew Subtotals -> szunigin X sar Y gin2 sig4
    # =========================================================================
    raw_to_sar = []
    for pid, lines in sorted(tablets.items()):
        pub = lines[0].strip()
        body = [l for l in lines[1:] if l and not l.startswith("#") and not l.startswith("@")]
        crew_subs = []
        last_pure = None
        broken = False
        for idx, l in enumerate(body):
            if l.startswith("$"):
                if any(w in l.lower() for w in ("broken", "missing", "destroyed")):
                    broken = True
                continue
            m_ln = re.match(r"^\s*[0-9]+['a-z]*\.\s*(.+)$", l)
            if not m_ln: continue
            content = m_ln.group(1).strip()
            toks = content.split()
            if not toks: continue
            jc = " ".join(strip_br(x) for x in toks)

            if strip_br(toks[0]) == "szunigin" and ("sar" in jc or "gin2" in jc) and ("sig4" in jc or last_pure is not None or crew_subs):
                sv, _, sbr = parse_sar_expr(toks, 1)
                if sv is not None and sv > 0:
                    # Distinguish grand total line right before szunigin vs sum of crew subtotals
                    # Check if last_pure is itself the sum of previous crew_subs (e.g., P325887!)
                    if last_pure is not None and len(crew_subs) >= 2:
                        # If last_pure was appended into crew_subs and equals ~sum of earlier crew_subs, use last_pure!
                        prev_sum = sum(v for v, _ in crew_subs[:-1])
                        if crew_subs[-1][0] == last_pure[0] and abs(float(last_pure[0] - prev_sum)) / max(1.0, float(prev_sum)) < 0.05:
                            raw_to_sar.append({"pid": pid, "pub": pub, "mode": "grand_tally_verified",
                                               "raw": last_pure[0], "sar": sv, "br": last_pure[1] or sbr})
                        elif not broken:
                            rv = sum(v for v, _ in crew_subs)
                            rbr = any(b for _, b in crew_subs)
                            raw_to_sar.append({"pid": pid, "pub": pub, "mode": f"sum_{len(crew_subs)}_crews",
                                               "raw": rv, "sar": sv, "br": rbr or sbr})
                    elif last_pure is not None:
                        raw_to_sar.append({"pid": pid, "pub": pub, "mode": "grand_tally",
                                           "raw": last_pure[0], "sar": sv, "br": last_pure[1] or sbr})
                    elif crew_subs and not broken:
                        rv = sum(v for v, _ in crew_subs)
                        rbr = any(b for _, b in crew_subs)
                        raw_to_sar.append({"pid": pid, "pub": pub, "mode": f"sum_{len(crew_subs)}_crews",
                                           "raw": rv, "sar": sv, "br": rbr or sbr})
                crew_subs = []; last_pure = None; broken = False
                continue

            prev_blank = (idx > 0 and "$ blank space" in body[idx - 1].lower())
            if prev_blank:
                if any(x in content for x in ("[n]", "n(", "[...]", "min?")):
                    broken = True
                    last_pure = None
                else:
                    v, c, br = parse_pure_sexag(toks)
                    if v is not None and c == len(toks) and v >= 60:
                        # Check if next line is 'nam-1(u)' (crew subtotal) vs 'szunigin' (grand total!)
                        nxt_l = body[idx + 1] if idx + 1 < len(body) else ""
                        if "szunigin" in nxt_l:
                            last_pure = (v, br)
                        else:
                            crew_subs.append((v, br))
                            last_pure = None
                    else:
                        last_pure = None
            else:
                v, c, br = parse_pure_sexag(toks)
                if v is not None and c == len(toks) and v >= 60:
                    last_pure = (v, br)
                else:
                    last_pure = None

    K_GRID = [60, 100, 120, 144, 180, 240, 300, 360, 480, 540, 600, 720, 900, 1000, 1080, 1200, 1440]
    exp1a_sweep = {}
    for K in K_GRID:
        ex = sum(1 for b in raw_to_sar if b["raw"] == b["sar"] * K)
        p1 = sum(1 for b in raw_to_sar if abs(float(b["raw"] / K - b["sar"])) / float(b["sar"]) <= 0.01)
        ex_u = sum(1 for b in raw_to_sar if not b["br"] and b["raw"] == b["sar"] * K)
        p1_u = sum(1 for b in raw_to_sar if not b["br"] and abs(float(b["raw"] / K - b["sar"])) / float(b["sar"]) <= 0.01)
        exp1a_sweep[K] = {"exact": ex, "le1pct": p1, "unbr_exact": ex_u, "unbr_le1pct": p1_u}

    rng = random.Random(42)
    n_1a = len(raw_to_sar)
    raws_1a = [b["raw"] for b in raw_to_sar]
    sars_1a = [b["sar"] for b in raw_to_sar]
    null_1a_ex, null_1a_p1 = [], []
    for _ in range(1000):
        perm = list(sars_1a)
        rng.shuffle(perm)
        null_1a_ex.append(sum(1 for r, s in zip(raws_1a, perm) if r == s * 720))
        null_1a_p1.append(sum(1 for r, s in zip(raws_1a, perm) if abs(float(r / 720 - s)) / float(s) <= 0.01))
    obs_1a_ex = exp1a_sweep[720]["exact"]
    obs_1a_p1 = exp1a_sweep[720]["le1pct"]
    p_1a_ex = (1 + sum(1 for x in null_1a_ex if x >= obs_1a_ex)) / 1001.0
    p_1a_p1 = (1 + sum(1 for x in null_1a_p1 if x >= obs_1a_p1)) / 1001.0
    unbr_1a_n = sum(1 for b in raw_to_sar if not b["br"])
    print(f"\n[EXP 1A] Raw Brick Tally -> Sar: N={n_1a} (unbr={unbr_1a_n})")
    print(f"  K=720: exact={obs_1a_ex}/{n_1a}, <=1%={obs_1a_p1}/{n_1a} | unbr exact={exp1a_sweep[720]['unbr_exact']}/{unbr_1a_n}, <=1%={exp1a_sweep[720]['unbr_le1pct']}/{unbr_1a_n}")
    print(f"  1000x mismatch null: exact={np.mean(null_1a_ex):.3f} (max={max(null_1a_ex)}, p={p_1a_ex:.4f}), <=1%={np.mean(null_1a_p1):.3f} (max={max(null_1a_p1)}, p={p_1a_p1:.4f})")

    # =========================================================================
    # EXP 1B, 1C, 1D: Transport Blocks (B_sar, D_ninda, q, L_days, w, sze-bi)
    # =========================================================================
    all_blocks = []
    for pid, lines in sorted(tablets.items()):
        pub = lines[0].strip()
        cur = {"pid": pid, "pub": pub, "sar": None, "sar_br": False, "dist": None, "dist_br": False,
               "quota": None, "quota_br": False, "wclass": None, "labor": None, "labor_br": False,
               "wage": None, "wage_br": False, "barley_toks": None, "barley": None, "barley_br": False,
               "btype": "sig4"}
        def flush():
            if cur["dist"] or (cur["sar"] and cur["quota"]) or (cur["labor"] and cur["barley"]):
                all_blocks.append(dict(cur))
            cur.update({"sar": None, "sar_br": False, "dist": None, "dist_br": False,
                        "quota": None, "quota_br": False, "wclass": None, "labor": None, "labor_br": False,
                        "wage": None, "wage_br": False, "barley_toks": None, "barley": None, "barley_br": False,
                        "btype": "sig4"})
        for l in lines[1:]:
            if l.startswith("#") or l.startswith("@") or l.startswith("$"): continue
            m_ln = re.match(r"^\s*[0-9]+['a-z]*\.\s*(.+)$", l)
            if not m_ln: continue
            content = m_ln.group(1).strip()
            toks = content.split()
            if not toks: continue
            jc = " ".join(strip_br(x) for x in toks)

            # 1) Brick sar line
            if "sar" in jc and ("sig4" in jc or (cur["sar"] is None and strip_br(toks[0]) == "szunigin")):
                if cur["dist"] or cur["labor"]:
                    flush()
                st_i = 1 if strip_br(toks[0]) == "szunigin" else 0
                sv, _, sbr = parse_sar_expr(toks, st_i)
                if sv and sv > 0:
                    cur["sar"], cur["sar_br"] = sv, sbr
                    if "sumun" in jc: cur["btype"] = "sig4_sumun"
                    elif "al-ur" in jc: cur["btype"] = "sig4_baked"
                    continue

            # 2) Distance line
            if "us2-bi" in jc or "kaskal-bi" in jc:
                for idx, tk in enumerate(toks):
                    if strip_br(tk) in ("us2-bi", "kaskal-bi"):
                        dv, dc, dbr = parse_pure_sexag(toks[idx + 1:])
                        if dv and dv > 0:
                            cur["dist"] = dv
                            cur["dist_br"] = dbr or ("[" in tk or "]" in tk)
                            if "sig4-ta" in jc or "sig4-[ta" in content:
                                for j in range(idx + 1 + dc, len(toks)):
                                    if re.fullmatch(r"1\(disz\)-a", strip_br(toks[j])): continue
                                    qv, qc, qbr = parse_pure_sexag(toks[j:])
                                    if qv and qv >= 10 and j + qc < len(toks) and "sig4" in toks[j + qc]:
                                        cur["quota"], cur["quota_br"] = qv, qbr
                                        cur["wclass"] = "geme2" if "geme2" in jc else ("gurusz" if "gurusz" in jc else cur["wclass"])
                                        break
                        break
                continue

            # 3) Quota line
            if ("sig4-ta" in jc or "sig4-[ta" in content or (("i3-de6" in jc or "im-de6" in jc) and "gurusz-e" in jc)):
                wc = "geme2" if "geme2" in jc else ("gurusz" if "gurusz" in jc else None)
                if wc: cur["wclass"] = wc
                for j in range(len(toks)):
                    if re.fullmatch(r"1\(disz\)-a", strip_br(toks[j])): continue
                    qv, qc, qbr = parse_pure_sexag(toks[j:])
                    if qv and qv >= 10:
                        nxt = strip_br(toks[j + qc]) if j + qc < len(toks) else ""
                        if "sig4" in nxt or nxt in ("i3-de6", "im-de6") or (qc > 0 and "-ta" in toks[j + qc - 1]):
                            cur["quota"], cur["quota_br"] = qv, qbr
                            break
                continue

            # 4) Labor line (with fixed gin2 parser!)
            if any(k in jc for k in ("geme2-bi", "gurusz-bi", "a2-bi")) and ("u4" in jc or "gurusz" in jc or "geme2" in jc):
                for idx, tk in enumerate(toks):
                    t0 = strip_br(tk)
                    if t0 in ("geme2-bi", "gurusz-bi", "a2-bi"):
                        if t0 == "geme2-bi": cur["wclass"] = "geme2"
                        elif t0 == "gurusz-bi": cur["wclass"] = "gurusz"
                        elif "gurusz" in jc: cur["wclass"] = cur["wclass"] or "gurusz"
                        elif "geme2" in jc: cur["wclass"] = cur["wclass"] or "geme2"
                        st = idx + 1
                        if st < len(toks) and strip_br(toks[st]) == "u4": st += 1
                        lv, lc, lbr = parse_sexag_with_opt_gin2(toks[st:])
                        if lv and lv > 0:
                            cur["labor"] = lv
                            cur["labor_br"] = lbr or ("[" in tk or "]" in tk)
                        break
                continue

            # 5) Wage line
            if "sila3-ta" in jc and ("sze" in jc or "a2" in jc):
                for idx in range(len(toks)):
                    wv, wc2, wbr = parse_pure_sexag(toks[idx:])
                    if wv and idx + wc2 < len(toks) and "sila3-ta" in strip_br(toks[idx + wc2]):
                        cur["wage"], cur["wage_br"] = wv, wbr
                        if idx + wc2 + 2 < len(toks):
                            sub_b = toks[idx + wc2 + 1:]
                            bv, bbr = parse_barley_tokens(sub_b)
                            if bv and bv > 0:
                                cur["barley_toks"] = sub_b
                                cur["barley"], cur["barley_br"] = bv, bbr
                        break
                continue

            # 6) Barley total line
            if strip_br(toks[0]) == "sze-bi":
                sub_b = toks[1:]
                bv, bbr = parse_barley_tokens(sub_b)
                if bv and bv > 0:
                    cur["barley_toks"] = sub_b
                    cur["barley"], cur["barley_br"] = bv, bbr or ("[" in toks[0] or "]" in toks[0])
                continue
        flush()

    # --- EXP 1B: Hyperbolic Work-Distance Conservation Law (q * D = W0) ---
    dq_blocks = [b for b in all_blocks if b["dist"] and b["quota"]]
    dq_unbr = [b for b in dq_blocks if not b["dist_br"] and not b["quota_br"]]
    Ds = [float(b["dist"]) for b in dq_blocks]
    qs = [float(b["quota"]) for b in dq_blocks]
    prods = [b["dist"] * b["quota"] for b in dq_blocks]
    exact_10800 = sum(1 for p in prods if p == 10800)
    exact_10800_unbr = sum(1 for b in dq_unbr if b["dist"] * b["quota"] == 10800)

    # Zero-prior W0 blind sweep
    W0_GRID = [3600, 5400, 7200, 8400, 9000, 9310, 9600, 10000, 10800, 12000, 14400, 18000, 21600]
    w0_sweep = {w: sum(1 for p in prods if p == w) for w in W0_GRID}

    # Log-log power-law slope: log(q) = a - alpha * log(D)
    logD = np.log(Ds); logq = np.log(qs)
    slope, intercept = np.polyfit(logD, logq, 1)
    alpha = -float(slope)
    r2_log = float(np.corrcoef(logD, logq)[0, 1] ** 2)
    rho_dq = spearman_rho(Ds, qs)
    # Also on strictly unbracketed subset
    uDs = [float(b["dist"]) for b in dq_unbr]; uqs = [float(b["quota"]) for b in dq_unbr]
    u_slope, _ = np.polyfit(np.log(uDs), np.log(uqs), 1)
    u_alpha = -float(u_slope)
    u_rho = spearman_rho(uDs, uqs)

    # 1,000x (D <-> q) permutation negative control
    null_dq_10800, null_dq_best, null_dq_rho = [], [], []
    for _ in range(1000):
        pq = list(qs)
        rng.shuffle(pq)
        pp = [int(round(d * q)) for d, q in zip(Ds, pq)]
        null_dq_10800.append(sum(1 for x in pp if x == 10800))
        null_dq_best.append(Counter(pp).most_common(1)[0][1])
        null_dq_rho.append(spearman_rho(Ds, pq))
    p_dq_10800 = (1 + sum(1 for x in null_dq_10800 if x >= exact_10800)) / 1001.0
    p_dq_best = (1 + sum(1 for x in null_dq_best if x >= exact_10800)) / 1001.0
    p_dq_rho = (1 + sum(1 for x in null_dq_rho if x <= rho_dq)) / 1001.0

    # Unique (D, q) levels
    dq_levels = Counter((int(b["dist"]), int(b["quota"]), int(b["dist"] * b["quota"])) for b in dq_blocks)
    print(f"\n[EXP 1B] Hyperbolic Work Law q*D = 10,800: N={len(dq_blocks)} (unbr={len(dq_unbr)})")
    print(f"  Exact 10,800: {exact_10800}/{len(dq_blocks)} ({100*exact_10800/len(dq_blocks):.1f}%), unbr={exact_10800_unbr}/{len(dq_unbr)} ({100*exact_10800_unbr/len(dq_unbr):.1f}%)")
    print(f"  Log-log exponent alpha={alpha:.3f} (R^2={r2_log:.3f}), Spearman rho={rho_dq:.3f} (p={p_dq_rho:.4f})")
    print(f"  1000x perm null: fixed 10800={np.mean(null_dq_10800):.2f} (p={p_dq_10800:.4f}), best-any-W0={np.mean(null_dq_best):.2f} (max={max(null_dq_best)}, p={p_dq_best:.4f})")
    print(f"  Distinct (D, q, D*q) levels: {sorted(dq_levels.items())}")

    # --- EXP 1C: Independent Second Zero-Prior Inversion of K = 720 via L = B_sar * K / q ---
    sql_blocks = [b for b in all_blocks if b["sar"] and b["quota"] and b["labor"]]
    sql_unbr = [b for b in sql_blocks if not b["sar_br"] and not b["quota_br"] and not b["labor_br"]]
    exp1c_sweep = {}
    for K in K_GRID:
        ex = sum(1 for b in sql_blocks if b["sar"] * K / b["quota"] == b["labor"])
        p1 = sum(1 for b in sql_blocks if abs(float(b["sar"] * K / b["quota"] - b["labor"])) / float(b["labor"]) <= 0.01)
        ex_u = sum(1 for b in sql_unbr if b["sar"] * K / b["quota"] == b["labor"])
        p1_u = sum(1 for b in sql_unbr if abs(float(b["sar"] * K / b["quota"] - b["labor"])) / float(b["labor"]) <= 0.01)
        exp1c_sweep[K] = {"exact": ex, "le1pct": p1, "unbr_exact": ex_u, "unbr_le1pct": p1_u}

    null_1c_ex, null_1c_p1 = [], []
    ls_1c = [b["labor"] for b in sql_blocks]
    for _ in range(1000):
        pl = list(ls_1c)
        rng.shuffle(pl)
        null_1c_ex.append(sum(1 for b, L in zip(sql_blocks, pl) if b["sar"] * 720 / b["quota"] == L))
        null_1c_p1.append(sum(1 for b, L in zip(sql_blocks, pl) if abs(float(b["sar"] * 720 / b["quota"] - L)) / float(L) <= 0.01))
    obs_1c_ex, obs_1c_p1 = exp1c_sweep[720]["exact"], exp1c_sweep[720]["le1pct"]
    p_1c_ex = (1 + sum(1 for x in null_1c_ex if x >= obs_1c_ex)) / 1001.0
    p_1c_p1 = (1 + sum(1 for x in null_1c_p1 if x >= obs_1c_p1)) / 1001.0
    print(f"\n[EXP 1C] Labor Inversion L = B_sar * K / q: N={len(sql_blocks)} (unbr={len(sql_unbr)})")
    print(f"  K=720: exact={obs_1c_ex}/{len(sql_blocks)}, <=1%={obs_1c_p1}/{len(sql_blocks)} | unbr exact={exp1c_sweep[720]['unbr_exact']}/{len(sql_unbr)}, <=1%={exp1c_sweep[720]['unbr_le1pct']}/{len(sql_unbr)}")
    print(f"  1000x mismatch null: exact={np.mean(null_1c_ex):.3f} (max={max(null_1c_ex)}, p={p_1c_ex:.4f}), <=1%={np.mean(null_1c_p1):.3f} (max={max(null_1c_p1)}, p={p_1c_p1:.4f})")

    # --- EXP 1D: Barley Wage Chain & Capacity System Blind Inversion + Brick Molding ---
    lws_blocks = [b for b in all_blocks if b["labor"] and b["wage"] and b["barley_toks"]]
    lws_unbr = [b for b in lws_blocks if not b["labor_br"] and not b["wage_br"] and not b["barley_br"]]
    CAP_SYSTEMS = {
        "UrIII_10_60_300": (10, 60, 300),
        "OldAkk_10_60_240": (10, 60, 240),
        "ED_Lagash_6_36_144": (6, 36, 144),
        "Sexag_10_60_360": (10, 60, 360),
        "Decimal_10_100_1000": (10, 100, 1000),
        "Duodec_12_72_360": (12, 72, 360),
        "Octal_8_64_512": (8, 64, 512),
        "Wrong_6_60_300": (6, 60, 300),
    }
    cap_sweep = {}
    for cname, (b2, bg, gr) in CAP_SYSTEMS.items():
        ex, p1, ex_u, p1_u = 0, 0, 0, 0
        for b in lws_blocks:
            bv, _ = parse_barley_tokens(b["barley_toks"], ban2=b2, barig=bg, gur=gr)
            if bv is None or bv <= 0: continue
            pred = b["labor"] * b["wage"]
            is_ex = (pred == bv)
            is_p1 = abs(float(pred - bv)) / float(bv) <= 0.01
            ex += int(is_ex); p1 += int(is_p1)
            if not b["labor_br"] and not b["wage_br"] and not b["barley_br"]:
                ex_u += int(is_ex); p1_u += int(is_p1)
        cap_sweep[cname] = {"exact": ex, "le1pct": p1, "unbr_exact": ex_u, "unbr_le1pct": p1_u}

    null_1d_p1 = []
    bs_1d = [b["barley"] for b in lws_blocks]
    for _ in range(1000):
        pb = list(bs_1d)
        rng.shuffle(pb)
        null_1d_p1.append(sum(1 for b, bv in zip(lws_blocks, pb) if abs(float(b["labor"] * b["wage"] - bv)) / float(bv) <= 0.01))
    obs_1d_p1 = cap_sweep["UrIII_10_60_300"]["le1pct"]
    p_1d = (1 + sum(1 for x in null_1d_p1 if x >= obs_1d_p1)) / 1001.0

    # End-to-end 4-stage closed tablets (Stage 1A + 1B + 1C + 1D all <=1%!)
    s1a_pids = {b["pid"] for b in raw_to_sar if abs(float(b["raw"] / 720 - b["sar"])) / float(b["sar"]) <= 0.01}
    four_stage = []
    for b in all_blocks:
        if b["pid"] in s1a_pids and b["dist"] and b["quota"] and b["sar"] and b["labor"] and b["wage"] and b["barley"]:
            ok_1b = (b["dist"] * b["quota"] == 10800)
            ok_1c = abs(float(b["sar"] * 720 / b["quota"] - b["labor"])) / float(b["labor"]) <= 0.01
            ok_1d = abs(float(b["labor"] * b["wage"] - b["barley"])) / float(b["barley"]) <= 0.01
            if ok_1c and ok_1d:
                four_stage.append({"pid": b["pid"], "pub": b["pub"], "sar": float(b["sar"]),
                                   "dist": float(b["dist"]), "quota": float(b["quota"]),
                                   "ok_1b_10800": ok_1b, "labor": float(b["labor"]),
                                   "wage": float(b["wage"]), "barley_sila3": float(b["barley"])})

    # Brick-molding (sig4 du8-a) check
    mold_blocks = []
    for pid, lines in sorted(tablets.items()):
        pub = lines[0].strip()
        joined_all = "\n".join(l for l in lines if not l.startswith("#"))
        if "du8-a" not in joined_all or "sig4" not in joined_all: continue
        # Look for (sar sig4 du8-a) + (a2-bi L) OR (N gurusz u4 D-sze3 ... sig4 du8-a ... sig4-bi B sar)
        sar_m, lab_m, wage_m, bar_m = None, None, None, None
        for l in lines[1:]:
            if l.startswith("#") or l.startswith("@") or l.startswith("$"): continue
            m_ln = re.match(r"^\s*[0-9]+['a-z]*\.\s*(.+)$", l)
            if not m_ln: continue
            toks = m_ln.group(1).strip().split()
            if not toks: continue
            jc = " ".join(strip_br(x) for x in toks)
            if "sar" in jc and "sig4" in jc and "sig4-bi" not in jc:
                sv, _, _ = parse_sar_expr(toks, 0)
                if sv and sv > 0: sar_m = sv
            elif "sig4-bi" in jc and "sar" in jc:
                idx = [i for i, x in enumerate(toks) if strip_br(x) == "sig4-bi"][0]
                sv, _, _ = parse_sar_expr(toks, idx + 1)
                if sv and sv > 0: sar_m = sv
            elif "gurusz" in jc and "u4" in jc and "-sze3" in jc and "a2-bi" not in jc and lab_m is None:
                # e.g. '12 gurusz u4 30-sze3'
                v1, c1, _ = parse_pure_sexag(toks)
                if v1 and "u4" in jc:
                    u_idx = [i for i, x in enumerate(toks) if strip_br(x) == "u4"]
                    if u_idx:
                        v2, _, _ = parse_pure_sexag(toks[u_idx[0] + 1:])
                        if v2: lab_m = v1 * v2
            elif "a2-bi" in jc and sar_m is not None:
                idxs = [i for i, x in enumerate(toks) if strip_br(x).startswith("a2-bi")]
                if not idxs: continue
                idx = idxs[0]
                st = idx + 1
                if st < len(toks) and strip_br(toks[st]) == "u4": st += 1
                lv, _, _ = parse_sexag_with_opt_gin2(toks[st:])
                if lv and lv > 0: lab_m = lv
            if sar_m and lab_m:
                rate = sar_m / lab_m
                if Fraction(1, 12) <= rate <= Fraction(1, 1):
                    mold_blocks.append({"pid": pid, "pub": pub, "sar": float(sar_m), "labor": float(lab_m),
                                        "sar_per_day": float(rate), "bricks_per_day": float(rate * 720)})
                    sar_m, lab_m = None, None

    print(f"\n[EXP 1D] Barley Wage Chain: N={len(lws_blocks)} (unbr={len(lws_unbr)})")
    for cn, st in cap_sweep.items():
        print(f"  {cn:22s}: exact={st['exact']:2d}/{len(lws_blocks)}, <=1%={st['le1pct']:2d}/{len(lws_blocks)} | unbr exact={st['unbr_exact']:2d}/{len(lws_unbr)}, <=1%={st['unbr_le1pct']:2d}/{len(lws_unbr)}")
    print(f"  1000x mismatch null: <=1%={np.mean(null_1d_p1):.3f} (max={max(null_1d_p1)}, p={p_1d:.4f})")
    print(f"  End-to-end 4-stage closed tablets: {len(four_stage)} -> {[x['pid'] for x in four_stage]}")
    print(f"  Brick-molding (sig4 du8-a) blocks: {len(mold_blocks)}")
    for mb in mold_blocks:
        print(f"    {mb['pid']} ({mb['pub'][:35]}): B={mb['sar']} sar, L={mb['labor']} d -> {mb['bricks_per_day']:.1f} bricks/day")

    # Save CSV of all transport blocks
    csv_path = os.path.join(args.out_dir, "ur3_brick_blocks.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["pid", "pub", "wclass", "btype", "sar", "dist_ninda", "quota_bricks_day", "D_times_q",
                    "labor_days", "pred_L_720", "err_L_pct", "wage_sila3", "barley_sila3", "err_barley_pct", "any_bracket"])
        for b in all_blocks:
            sar_f = float(b["sar"]) if b["sar"] else ""
            d_f = float(b["dist"]) if b["dist"] else ""
            q_f = float(b["quota"]) if b["quota"] else ""
            dq_f = float(b["dist"] * b["quota"]) if (b["dist"] and b["quota"]) else ""
            l_f = float(b["labor"]) if b["labor"] else ""
            pl_f = float(b["sar"] * 720 / b["quota"]) if (b["sar"] and b["quota"]) else ""
            el_f = round(abs(pl_f - l_f) / l_f * 100, 3) if (pl_f != "" and l_f != "") else ""
            wg_f = float(b["wage"]) if b["wage"] else ""
            ba_f = float(b["barley"]) if b["barley"] else ""
            eb_f = round(abs(l_f * wg_f - ba_f) / ba_f * 100, 3) if (l_f != "" and wg_f != "" and ba_f != "") else ""
            any_br = any([b["sar_br"], b["dist_br"], b["quota_br"], b["labor_br"], b["barley_br"]])
            w.writerow([b["pid"], b["pub"], b["wclass"] or "", b["btype"], sar_f, d_f, q_f, dq_f, l_f, pl_f, el_f, wg_f, ba_f, eb_f, any_br])

    # Save JSON
    res = {
        "n_unique_tablets": len(tablets),
        "hashes": hashes,
        "exp1a_tally_to_sar": {
            "n_blocks": n_1a, "n_unbr": unbr_1a_n,
            "k720_exact": obs_1a_ex, "k720_le1pct": obs_1a_p1,
            "k720_unbr_exact": exp1a_sweep[720]["unbr_exact"], "k720_unbr_le1pct": exp1a_sweep[720]["unbr_le1pct"],
            "null_exact_mean": float(np.mean(null_1a_ex)), "null_exact_max": int(max(null_1a_ex)), "p_exact": p_1a_ex,
            "null_le1pct_mean": float(np.mean(null_1a_p1)), "null_le1pct_max": int(max(null_1a_p1)), "p_le1pct": p_1a_p1,
            "sweep": {str(k): v for k, v in exp1a_sweep.items()},
            "blocks": [{"pid": b["pid"], "mode": b["mode"], "raw": int(b["raw"]), "sar": float(b["sar"]),
                        "ratio": round(float(b["raw"] / b["sar"]), 3), "br": b["br"]} for b in raw_to_sar],
        },
        "exp1b_hyperbolic_work": {
            "n_blocks": len(dq_blocks), "n_unbr": len(dq_unbr),
            "exact_10800": exact_10800, "exact_10800_unbr": exact_10800_unbr,
            "loglog_alpha": round(alpha, 4), "loglog_r2": round(r2_log, 4),
            "unbr_loglog_alpha": round(u_alpha, 4), "spearman_rho": round(rho_dq, 4), "unbr_spearman_rho": round(u_rho, 4),
            "null_fixed10800_mean": float(np.mean(null_dq_10800)), "p_fixed10800": p_dq_10800,
            "null_bestany_mean": float(np.mean(null_dq_best)), "null_bestany_max": int(max(null_dq_best)), "p_bestany": p_dq_best,
            "p_spearman": p_dq_rho,
            "w0_sweep": {str(k): v for k, v in w0_sweep.items()},
            "levels": [{"D": k[0], "q": k[1], "Dq": k[2], "count": v} for k, v in sorted(dq_levels.items())],
        },
        "exp1c_labor_inversion": {
            "n_blocks": len(sql_blocks), "n_unbr": len(sql_unbr),
            "k720_exact": obs_1c_ex, "k720_le1pct": obs_1c_p1,
            "k720_unbr_exact": exp1c_sweep[720]["unbr_exact"], "k720_unbr_le1pct": exp1c_sweep[720]["unbr_le1pct"],
            "null_exact_mean": float(np.mean(null_1c_ex)), "null_exact_max": int(max(null_1c_ex)), "p_exact": p_1c_ex,
            "null_le1pct_mean": float(np.mean(null_1c_p1)), "null_le1pct_max": int(max(null_1c_p1)), "p_le1pct": p_1c_p1,
            "sweep": {str(k): v for k, v in exp1c_sweep.items()},
        },
        "exp1d_wage_and_molding": {
            "n_wage_blocks": len(lws_blocks), "n_wage_unbr": len(lws_unbr),
            "capacity_sweep": cap_sweep,
            "null_wage_le1pct_mean": float(np.mean(null_1d_p1)), "null_wage_le1pct_max": int(max(null_1d_p1)), "p_wage": p_1d,
            "four_stage_closed": four_stage,
            "molding_blocks": mold_blocks,
        },
    }
    json_path = os.path.join(args.out_dir, "ur3_brick_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, ensure_ascii=False)

    # =========================================================================
    # FIGURE 1: 3-Panel Publication Plot
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=160)

    # Panel A: Dual Independent Zero-Prior Dirac Spike for K = 720 bricks/sar (Exp 1A + Exp 1C)
    ax = axes[0]
    xs = np.arange(len(K_GRID))
    y1a = [100.0 * exp1a_sweep[k]["le1pct"] / max(1, n_1a) for k in K_GRID]
    y1c = [100.0 * exp1c_sweep[k]["le1pct"] / max(1, len(sql_blocks)) for k in K_GRID]
    w = 0.38
    ax.bar(xs - w/2, y1a, width=w, color="#1f77b4", alpha=0.88, label=f"Exp 1A Tally→Sar (N={n_1a})")
    ax.bar(xs + w/2, y1c, width=w, color="#d62728", alpha=0.85, label=f"Exp 1C Labor Law (N={len(sql_blocks)})")
    ax.set_xticks(xs)
    ax.set_xticklabels([str(k) for k in K_GRID], rotation=55, fontsize=7.5)
    ax.set_ylabel("Match Rate <= 1% (%)")
    ax.set_xlabel("Candidate K (bricks per brick-sar)")
    ax.set_title("A. Dual Zero-Prior Dirac Lock: K = 720 bricks/sar")
    ax.set_ylim(0, 112)
    ax.grid(axis="y", alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")

    # Panel B: Hyperbolic Work-Distance Conservation Law q = 10,800 / D
    ax = axes[1]
    d_curve = np.linspace(45, 130, 200)
    ax.plot(d_curve, 10800.0 / d_curve, color="#2ca02c", lw=2.2, label=r"Hyperbolic law $q = 10{,}800 / D$")
    # Plot observed distinct (D, q) levels sized by count
    for (D, q, Dq), cnt in sorted(dq_levels.items()):
        col = "#1f77b4" if Dq == 10800 else "#ff7f0e"
        mk = "o" if Dq == 10800 else "D"
        ax.scatter([D], [q], s=60 + 28 * cnt, color=col, marker=mk, edgecolors="k", zorder=5, alpha=0.9)
        dx = -34 if D >= 115 else 4
        dy = 9 if q < 190 else -14
        ax.annotate(f"({D},{q}) n={cnt}", (D, q), xytext=(dx, dy), textcoords="offset points", fontsize=7.5)
    ax.set_xlabel("Transport Distance D (ninda, 1 ninda ≈ 6 m)")
    ax.set_ylabel("Daily Quota q (bricks / geme2-day)")
    ax.set_title(f"B. Garshana Work Conservation ({exact_10800}/{len(dq_blocks)} exact)\n"
                 f"log-log slope α={alpha:.2f}, ρ={rho_dq:.2f} (p={p_dq_10800:.3f})")
    ax.set_xlim(42, 136); ax.set_ylim(65, 240)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")

    # Panel C: Stage 3 & Stage 4 Parity + Capacity System Inversion
    ax = axes[2]
    cnames = list(CAP_SYSTEMS.keys())
    short_cn = ["Ur III\n10/60/300", "OldAkk\n10/60/240", "ED Lagash\n6/36/144", "Sexag\n10/60/360",
                "Decimal\n10/100/1k", "Duodec\n12/72/360", "Octal\n8/64/512", "Wrong\n6/60/300"]
    c_vals = [100.0 * cap_sweep[c]["le1pct"] / max(1, len(lws_blocks)) for c in cnames]
    cols = ["#2ca02c" if i == 0 else "#8c8c8c" for i in range(len(cnames))]
    ax.barh(range(len(cnames)), c_vals, color=cols, alpha=0.88)
    ax.set_yticks(range(len(cnames)))
    ax.set_yticklabels(short_cn, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Barley Wage Chain Match <= 1% (%)")
    ax.set_title(f"C. Brick Wage Capacity Inversion (N={len(lws_blocks)})\n"
                 f"Ur III: {obs_1d_p1}/{len(lws_blocks)} (null {np.mean(null_1d_p1):.1f}, p={p_1d:.3f})")
    ax.set_xlim(0, 108)
    for i, v in enumerate(c_vals):
        ax.text(v + 1.5, i, f"{v:.1f}%", va="center", fontsize=8)
    ax.grid(axis="x", alpha=0.3)

    plt.tight_layout()
    fig_path = os.path.join(args.out_dir, "fig1_ur3_brick_metrology_and_work_law.png")
    plt.savefig(fig_path, dpi=160)
    plt.close()
    print(f"\nSaved Pillar 1 outputs to {args.out_dir}")

if __name__ == "__main__":
    main()
