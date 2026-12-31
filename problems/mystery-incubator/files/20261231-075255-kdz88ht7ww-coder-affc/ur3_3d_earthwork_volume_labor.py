#!/usr/bin/env python3
"""
Pillar 1: Ur III 3D Anisotropic Earthwork Volume Metrology, Trapezoidal Dike Batter,
Statutory Labor-Productivity Norms, and Complete Volume->Labor->Barley Wage Chain
(~2100-2000 BC, CDLI Public Domain ATF)
====================================================================================
All calculations use exact rational arithmetic (fractions.Fraction) and strictly
ignore all modern '#tr.en:' / '# calculation:' comment lines.

Experiments:
- Exp 1A (3D Anisotropic Volume Law & Trapezoidal Batter):
  Extracts clean (L, W, H/D, optional bar-ta -> V_sar) blocks from Ur III hydraulic
  engineering / dike / canal tablets. Runs zero-prior 2D blind grid sweep over
  (kusz3_per_ninda, vertical_scale) proving anisotropic 1 volume-sar = 1 ninda^2 * 1 kusz3
  vs isotropic 1 ninda^3 and wrong-base negative controls, plus 1,000x mismatch null.
- Exp 1B (Statutory Hydraulic Labor-Norm Law):
  Extracts clean (V_sahar, rate_gin2/day -> a2-bi gurusz-days) blocks. Runs zero-prior
  1D blind sweep over gin2_per_sar uniquely locking 60 gin2/sar, 1,000x mismatch null,
  and maps the discrete Ur III state excavation productivity spectrum (5..20 gin2/day).
- Exp 1C (Labor/Volume -> Barley Wage Chain & Capacity Inversion):
  Extracts clean (V/Labor, wage_sila3/day -> sze-bi barley) blocks in earthwork accounts.
  Zero-prior blind inversion of Ur III grain capacity (1 ban2=10, 1 barig=60, 1 gur=300 sila3)
  plus 1,000x mismatch permutation negative control.

Usage:
    python ur3_3d_earthwork_volume_labor.py [--download] [--data-dir .local-data] [--out-dir .local-data/work]
"""
import argparse, csv, hashlib, json, os, random, re, urllib.request
from collections import Counter
from fractions import Fraction

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

URLS = {
    "ur3_sahar_gid2_dagal.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sahar&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=gid2&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=dagal&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sahar_bi.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sahar-bi&simple-field%5B0%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_gid2_sukud.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=gid2&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=sukud&simple-field%5B1%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_gid2_bur3.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=gid2&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=bur3&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=dagal&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sahar_gurusz.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sahar&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=gurusz&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=sar&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sahar_ninda.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sahar&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=ninda&simple-field%5B1%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_gin2_ta_a2_bi.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=gin2-ta&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=a2-bi&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=sahar&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_sahar_sila3_sze.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=sahar&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=sila3-ta&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=sze-bi&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
    "ur3_gurusz_sila3_sze.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Ur+III+%28ca.+2100-2000+BC%29&simple-value%5B0%5D=gurusz&simple-field%5B0%5D=transliteration&simple-op%5B1%5D=AND&simple-value%5B1%5D=sila3-ta&simple-field%5B1%5D=transliteration&simple-op%5B2%5D=AND&simple-value%5B2%5D=sze-bi&simple-field%5B2%5D=transliteration&format=atf&aspect=inscriptions&limit=500",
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

NUM_MAP = {
    "szar2": Fraction(3600), "szar'u": Fraction(36000),
    "gesz'u": Fraction(600), "gesz2": Fraction(60),
    "u": Fraction(10), "disz": Fraction(1), "asz": Fraction(1),
    "disz@t": Fraction(1), "disz@v": Fraction(1),
}
FRAC_RE = re.compile(r'^(\d+)/(\d+)\(([^)]+)\)$')
INT_RE = re.compile(r'^(\d+)\(([^)]+)\)$')

def parse_sexagesimal_tokens(tokens):
    if not tokens:
        return None
    total = Fraction(0)
    sign = Fraction(1)
    found = False
    for tok in tokens:
        t = tok.strip("#!?*<>")
        if t == "la2":
            sign = Fraction(-1)
            continue
        m = FRAC_RE.match(t)
        if m:
            num, den, unit = int(m.group(1)), int(m.group(2)), m.group(3).split("@")[0]
            if unit in ("disz", "asz"):
                total += sign * Fraction(num, den)
                found = True
                sign = Fraction(1)
                continue
        m = INT_RE.match(t)
        if m:
            val, unit = int(m.group(1)), m.group(2)
            base_u = unit.split("@")[0]
            if unit in NUM_MAP:
                total += sign * val * NUM_MAP[unit]
                found = True
                sign = Fraction(1)
                continue
            if base_u in NUM_MAP:
                total += sign * val * NUM_MAP[base_u]
                found = True
                sign = Fraction(1)
                continue
    return total if found else None

def is_num_tok(tok):
    t = tok.strip("#!?*<>")
    if t == "la2":
        return True
    m = FRAC_RE.match(t) or INT_RE.match(t)
    if not m:
        return False
    u = m.groups()[-1]
    return (u in NUM_MAP) or (u.split("@")[0] in NUM_MAP)

def parse_dim_val(tokens, kusz3_per_ninda=Fraction(12), szu_si_per_kusz3=Fraction(30), target_unit="ninda"):
    val_ninda = Fraction(0)
    buf = []
    seen_any = False
    for tok in tokens:
        t = tok.strip("#!?*<>")
        if is_num_tok(t):
            buf.append(t)
        elif t in ("ninda", "nindan"):
            v = parse_sexagesimal_tokens(buf)
            if v is None: return None
            val_ninda += v
            buf = []; seen_any = True
        elif t == "kusz3":
            v = parse_sexagesimal_tokens(buf)
            if v is None: return None
            val_ninda += v / kusz3_per_ninda
            buf = []; seen_any = True
        elif t == "gi":
            v = parse_sexagesimal_tokens(buf)
            if v is None: return None
            val_ninda += v / Fraction(2)
            buf = []; seen_any = True
        elif t in ("szu-si", "szu"):
            v = parse_sexagesimal_tokens(buf)
            if v is None: return None
            val_ninda += v / (kusz3_per_ninda * szu_si_per_kusz3)
            buf = []; seen_any = True
        elif t in ("us2", "esze2"):
            v = parse_sexagesimal_tokens(buf)
            if v is None: return None
            val_ninda += v * Fraction(60 if t == "us2" else 10)
            buf = []; seen_any = True
    if not seen_any:
        return None
    if target_unit == "kusz3":
        return val_ninda * kusz3_per_ninda
    return val_ninda

def parse_sahar_sar(line, gin2_per_sar=Fraction(60)):
    toks = [t.strip("#!?*<>") for t in line.split()]
    if toks and re.match(r"^\d+'?\.$", toks[0]):
        toks = toks[1:]
    val = Fraction(0)
    buf = []
    found = False
    for t in toks:
        if is_num_tok(t):
            buf.append(t)
        elif t in ("sar", "sar-am3", "sar-ta"):
            if t == "sar-ta":
                return None
            v = parse_sexagesimal_tokens(buf)
            if v is not None:
                val += v
                found = True
            buf = []
        elif t in ("gin2", "gin2-am3"):
            v = parse_sexagesimal_tokens(buf)
            if v is not None:
                val += v / gin2_per_sar
                found = True
            buf = []
        elif t in ("iku", "esze3", "bur3"):
            return None
        else:
            buf = []
    return val if (found and val > 0) else None

def parse_labor_days(line, gin2_per_day=Fraction(60)):
    toks = [t.strip("#!?*<>") for t in line.split()]
    if toks and re.match(r"^\d+'?\.$", toks[0]):
        toks = toks[1:]
    start = -1
    for i, t in enumerate(toks):
        if t in ("a2-bi", "gurusz-bi"):
            start = i + 1
            break
    if start < 0:
        return None
    sub = toks[start:]
    toks_clause = []
    for t in sub:
        t_c = re.sub(r"-(kam|am3)$", "", t)
        if t_c in ("gurusz", "u4", "1(disz)-sze3"):
            if toks_clause: break
            continue
        if is_num_tok(t_c) or t_c == "gin2":
            toks_clause.append(t_c)
        else:
            if toks_clause: break
    if not toks_clause:
        return None
    if "gin2" in toks_clause:
        gi = toks_clause.index("gin2")
        before = toks_clause[:gi]
        if not before:
            return None
        split_idx = len(before) - 1
        while split_idx > 0:
            prev_t = before[split_idx - 1]
            cur_t = before[split_idx]
            if "/" in prev_t:
                break
            m1 = INT_RE.match(prev_t); m2 = INT_RE.match(cur_t)
            if m1 and m2:
                u1 = NUM_MAP.get(m1.group(2).split("@")[0], Fraction(0))
                u2 = NUM_MAP.get(m2.group(2).split("@")[0], Fraction(0))
                if u1 <= u2:
                    break
            split_idx -= 1
        day_part = before[:split_idx]
        gin_part = before[split_idx:]
        vd = parse_sexagesimal_tokens(day_part) or Fraction(0)
        vg = parse_sexagesimal_tokens(gin_part) or Fraction(0)
        res = vd + vg / gin2_per_day
        return res if res > 0 else None
    else:
        res = parse_sexagesimal_tokens(toks_clause)
        return res if (res is not None and res > 0) else None

def parse_barley_sila3(line, ban2=Fraction(10), barig=Fraction(60), gur=Fraction(300)):
    toks = [t.strip("#!?*<>") for t in line.split()]
    if toks and re.match(r"^\d+'?\.$", toks[0]):
        toks = toks[1:]
    if "sze-bi" not in toks:
        return None
    sub = toks[toks.index("sze-bi") + 1:]
    total = Fraction(0)
    buf = []
    found = False
    for t in sub:
        m = INT_RE.match(t)
        mf = FRAC_RE.match(t)
        if m:
            val, u = int(m.group(1)), m.group(2).split("@")[0]
            if u == "asz":
                total += val * gur; found = True; continue
            elif u == "barig":
                total += val * barig; found = True; continue
            elif u == "ban2":
                total += val * ban2; found = True; continue
            elif u in ("gesz2", "u", "disz", "gesz'u", "szar2"):
                buf.append(t); continue
        elif mf:
            buf.append(t); continue
        elif t == "la2":
            buf.append(t); continue
        elif t == "sila3":
            v = parse_sexagesimal_tokens(buf)
            if v is not None:
                total += v; found = True
            buf = []; continue
        elif t == "gur":
            if buf:
                v = parse_sexagesimal_tokens(buf)
                if v is not None:
                    total += v * gur; found = True
                buf = []
            break
        elif t == "gin2":
            v = parse_sexagesimal_tokens(buf)
            if v is not None:
                total += v / Fraction(60); found = True
            buf = []; continue
        else:
            if found: break
    return total if (found and total > 0) else None

def extract_3d_blocks(tablets):
    blocks = []
    for pid, txt in sorted(tablets.items()):
        lines = [l.strip() for l in txt.splitlines() if l.strip() and not l.startswith("#")]
        for i, l in enumerate(lines):
            if "[" in l or "]" in l or " x " in l or "..." in l:
                continue
            if "gid2" not in l or "dagal" not in l or ("bur3" not in l and "sukud" not in l):
                continue
            toks = [t.strip("#!?*<>") for t in l.split()]
            if toks and re.match(r"^\d+'?\.$", toks[0]):
                toks = toks[1:]
            try:
                ig = toks.index("gid2")
                idag = toks.index("dagal")
                ih = toks.index("sukud") if "sukud" in toks else toks.index("bur3")
            except ValueError:
                continue
            if not (0 < ig < idag < ih):
                continue
            raw_L = toks[:ig]
            raw_W = toks[ig+1:idag]
            raw_H = toks[idag+1:ih]
            tail = toks[ih+1:]
            raw_bar_gin2 = None
            if "gin2" in tail and ("bar-ta" in tail or "bar" in tail):
                gi = tail.index("gin2")
                raw_bar_gin2 = tail[:gi]
            L0 = parse_dim_val(raw_L, target_unit="ninda")
            W0 = parse_dim_val(raw_W, target_unit="ninda")
            H0 = parse_dim_val(raw_H, target_unit="kusz3")
            if L0 is None or W0 is None or H0 is None or L0 <= 0 or W0 <= 0 or H0 <= 0:
                continue
            rec_line = None
            kab_line = None
            for off in (1, 2):
                if i + off >= len(lines): break
                cand = lines[i + off]
                if "[" in cand or "]" in cand or " x " in cand:
                    break
                if "gid2" in cand and "dagal" in cand:
                    break
                if "kab2-ku5" in cand and ("sar" in cand or "gin2" in cand) and off == 1:
                    kab_line = cand
                    continue
                if any(k in cand for k in ("sahar-bi", "kin-bi", "a-sza3")):
                    if "sar" in cand or "gin2" in cand:
                        rec_line = cand
                        break
            if rec_line is None or "kab2-ku5" in rec_line:
                continue
            V_rec = parse_sahar_sar(rec_line)
            if V_rec is None or V_rec <= 0:
                continue
            blocks.append({
                "pid": pid, "dim_line": l, "vol_line": rec_line, "kab_line": kab_line,
                "raw_L": raw_L, "raw_W": raw_W, "raw_H": raw_H,
                "raw_bar_gin2": raw_bar_gin2,
                "L_ninda": L0, "W_ninda": W0, "H_kusz3": H0,
                "has_kusz3_W": ("kusz3" in raw_W),
                "dim_type": "sukud" if "sukud" in toks else "bur3",
                "V_rec": V_rec,
            })
    return blocks

def extract_labor_blocks(tablets):
    blocks = []
    for pid, txt in sorted(tablets.items()):
        lines = [l.strip() for l in txt.splitlines() if l.strip() and not l.startswith("#")]
        for i, l in enumerate(lines):
            if "[" in l or "]" in l or " x " in l or "gin2-ta" not in l:
                continue
            if "gurusz" not in l and (i == 0 or "gurusz" not in lines[i-1]):
                continue
            toks = [t.strip("#!?*<>") for t in l.split()]
            if toks and re.match(r"^\d+'?\.$", toks[0]):
                toks = toks[1:]
            if "gin2-ta" not in toks:
                continue
            ig = toks.index("gin2-ta")
            rbuf = []
            j = ig - 1
            while j >= 0 and is_num_tok(toks[j]):
                rbuf.insert(0, toks[j]); j -= 1
            rate = parse_sexagesimal_tokens(rbuf)
            if rate is None or rate <= 0 or rate > 60:
                continue
            vol_line, V_sar = None, None
            if ("sar" in l or "gin2 " in l) and ("sahar" in l or "kin" in l):
                pre = l.split("gurusz")[0]
                v_try = parse_sahar_sar(pre)
                if v_try is not None:
                    V_sar = v_try; vol_line = l
            if V_sar is None and i > 0:
                prev = lines[i-1]
                if "[" not in prev and "]" not in prev and " x " not in prev and ("sahar" in prev or "kin" in prev):
                    v_try = parse_sahar_sar(prev)
                    if v_try is not None:
                        V_sar = v_try; vol_line = prev
            if V_sar is None:
                continue
            lab_line, L_days = None, None
            if "a2-bi" in l or "gurusz-bi" in l:
                L_days = parse_labor_days(l)
                if L_days is not None: lab_line = l
            if L_days is None:
                for off in (1, 2):
                    if i + off >= len(lines): break
                    nxt = lines[i + off]
                    if "[" in nxt or "]" in nxt or " x " in nxt or "gin2-ta" in nxt: break
                    if "a2-bi" in nxt or "gurusz-bi" in nxt:
                        lt = parse_labor_days(nxt)
                        if lt is not None:
                            L_days = lt; lab_line = nxt; break
            if L_days is None:
                continue
            blocks.append({
                "pid": pid, "vol_line": vol_line, "rate_line": l, "lab_line": lab_line,
                "V_sar": V_sar, "rate_gin2": rate, "L_days": L_days
            })
    return blocks

def extract_wage_blocks(tablets):
    blocks = []
    for pid, txt in sorted(tablets.items()):
        lines = [l.strip() for l in txt.splitlines() if l.strip() and not l.startswith("#")]
        for i, l in enumerate(lines):
            if "[" in l or "]" in l or " x " in l or "sila3-ta" not in l:
                continue
            toks = [t.strip("#!?*<>") for t in l.split()]
            if toks and re.match(r"^\d+'?\.$", toks[0]):
                toks = toks[1:]
            if "sila3-ta" not in toks:
                continue
            is_i = toks.index("sila3-ta")
            wbuf = []
            j = is_i - 1
            while j >= 0 and is_num_tok(toks[j]):
                wbuf.insert(0, toks[j]); j -= 1
            wage = parse_sexagesimal_tokens(wbuf)
            if wage is None or wage <= 0 or wage > 30:
                continue
            sze_line = None
            for off in (0, 1, 2, 3):
                if i + off >= len(lines): break
                cand = lines[i + off]
                if "[" in cand or "]" in cand or " x " in cand: continue
                if "sze-bi" in cand:
                    sze_line = cand; break
            if sze_line is None:
                continue
            barley = parse_barley_sila3(sze_line)
            if barley is None:
                continue
            L_days, src_kind = None, None
            for back in (1, 2, 3):
                if i - back < 0: break
                prev = lines[i - back]
                if "[" in prev or "]" in prev or " x " in prev: continue
                if "a2-bi" in prev or "gurusz-bi" in prev:
                    lt = parse_labor_days(prev)
                    if lt is not None:
                        L_days = lt; src_kind = "from_labor"; break
                elif "gurusz" in prev and "u4" in prev and "1(disz)-sze3" in prev:
                    pt = [t.strip("#!?*<>") for t in prev.split()]
                    if pt and re.match(r"^\d+'?\.$", pt[0]): pt = pt[1:]
                    gbuf = []
                    for t in pt:
                        if is_num_tok(t): gbuf.append(t)
                        else: break
                    lt = parse_sexagesimal_tokens(gbuf)
                    if lt is not None and lt > 0:
                        L_days = lt; src_kind = "from_gurusz"; break
            if L_days is None and i >= 2:
                p1, p2 = lines[i-1], lines[i-2]
                if "[" not in p1 and "[" not in p2 and "gin2-ta" in p1 and "sar" in p2:
                    pt = [t.strip("#!?*<>") for t in p1.split()]
                    if "gin2-ta" in pt:
                        ig = pt.index("gin2-ta")
                        rb = []
                        j = ig - 1
                        while j >= 0 and is_num_tok(pt[j]):
                            rb.insert(0, pt[j]); j -= 1
                        rt = parse_sexagesimal_tokens(rb)
                        vs = parse_sahar_sar(p2)
                        if rt and vs:
                            L_days = vs * Fraction(60) / rt
                            src_kind = "direct_3stage_V_rate_wage"
            if L_days is None:
                continue
            blocks.append({
                "pid": pid, "src_kind": src_kind, "wage_line": l, "sze_line": sze_line,
                "L_days": L_days, "wage_sila3": wage, "barley_sila3": barley,
            })
    return blocks

def perm_mismatch_test(preds, recs, tol=0.01, n_perm=1000, seed=42):
    rng = random.Random(seed)
    n = len(preds)
    obs = sum(1 for p, r in zip(preds, recs) if abs(p - r) / r <= tol)
    obs_exact = sum(1 for p, r in zip(preds, recs) if p == r)
    idx = list(range(n))
    hits, hits_ex = [], []
    for _ in range(n_perm):
        rng.shuffle(idx)
        h = sum(1 for a, b in zip(preds, (recs[j] for j in idx)) if abs(a - b) / b <= tol)
        he = sum(1 for a, b in zip(preds, (recs[j] for j in idx)) if a == b)
        hits.append(h); hits_ex.append(he)
    p_tol = (1 + sum(1 for h in hits if h >= obs)) / (n_perm + 1)
    p_ex = (1 + sum(1 for h in hits_ex if h >= obs_exact)) / (n_perm + 1)
    return {
        "n": n, "obs_exact": obs_exact, "pct_exact": round(100.0 * obs_exact / max(1, n), 2),
        "obs_tol": obs, "pct_tol": round(100.0 * obs / max(1, n), 2),
        "null_mean_tol": round(float(np.mean(hits)), 3), "null_max_tol": int(max(hits)) if hits else 0,
        "p_tol": round(p_tol, 4),
        "null_mean_exact": round(float(np.mean(hits_ex)), 3), "null_max_exact": int(max(hits_ex)) if hits_ex else 0,
        "p_exact": round(p_ex, 4),
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/work")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    hashes = ensure_data(args.data_dir, download=args.download)

    tablets = {}
    for fn in URLS:
        txt = open(os.path.join(args.data_dir, fn), encoding="utf-8", errors="replace").read()
        for t in re.split(r'(?=^&P\d+)', txt, flags=re.M):
            m = re.match(r'^&(P\d+)', t)
            if m:
                tablets[m.group(1)] = t
    print(f"Loaded {len(tablets)} unique Ur III hydraulic/earthwork tablets")

    # === EXP 1A: 3D ANISOTROPIC VOLUME ===
    b3d = extract_3d_blocks(tablets)
    b3d_tabs = sorted(set(b["pid"] for b in b3d))
    b3d_kuszW = [b for b in b3d if b["has_kusz3_W"]]
    b3d_bar = [b for b in b3d if b["raw_bar_gin2"] is not None]
    b3d_kab = [b for b in b3d if b["kab_line"] is not None]
    print(f"\n=== EXP 1A: 3D Volume ({len(b3d)} clean blocks across {len(b3d_tabs)} tablets; kusz3_W={len(b3d_kuszW)}, batter_bar={len(b3d_bar)}, kab2ku5_addon={len(b3d_kab)}) ===")

    def eval_3d_model(blks, kpn=Fraction(12), vdiv=Fraction(1), use_bar=True, use_kab=True, gps=Fraction(60)):
        preds, recs = [], []
        for b in blks:
            L = parse_dim_val(b["raw_L"], kusz3_per_ninda=kpn, target_unit="ninda")
            W = parse_dim_val(b["raw_W"], kusz3_per_ninda=kpn, target_unit="ninda")
            H = parse_dim_val(b["raw_H"], kusz3_per_ninda=kpn, target_unit="kusz3")
            V = L * W * H / vdiv
            if use_bar and b["raw_bar_gin2"] is not None:
                bg = parse_sexagesimal_tokens(b["raw_bar_gin2"]) or Fraction(0)
                V += L * (bg / gps)
            if use_kab and b["kab_line"] is not None:
                kv = parse_sahar_sar(b["kab_line"], gin2_per_sar=gps) or Fraction(0)
                V += kv
            vr = parse_sahar_sar(b["vol_line"], gin2_per_sar=gps)
            preds.append(V); recs.append(vr)
        return preds, recs

    p_true, r_true = eval_3d_model(b3d, Fraction(12), Fraction(1), use_bar=True, use_kab=True)
    p_nobar, _ = eval_3d_model(b3d, Fraction(12), Fraction(1), use_bar=False, use_kab=False)
    res_1a_true = perm_mismatch_test(p_true, r_true, tol=0.01)
    res_1a_nobar = perm_mismatch_test(p_nobar, r_true, tol=0.01)
    pk_true, rk_true = eval_3d_model(b3d_kuszW, Fraction(12), Fraction(1), use_bar=True, use_kab=True)
    res_1a_kuszW = perm_mismatch_test(pk_true, rk_true, tol=0.01)
    pb_true, rb_true = eval_3d_model(b3d_bar, Fraction(12), Fraction(1), use_bar=True, use_kab=False)
    pb_nobar, _ = eval_3d_model(b3d_bar, Fraction(12), Fraction(1), use_bar=False, use_kab=False)
    pkab_true, rkab_true = eval_3d_model(b3d_kab, Fraction(12), Fraction(1), use_bar=True, use_kab=True)
    pkab_no, _ = eval_3d_model(b3d_kab, Fraction(12), Fraction(1), use_bar=True, use_kab=False)
    print(f"  All 3D (+batter+kab2): exact={res_1a_true['obs_exact']}/{res_1a_true['n']} ({res_1a_true['pct_exact']}%), <=1%={res_1a_true['obs_tol']}/{res_1a_true['n']} ({res_1a_true['pct_tol']}%), null={res_1a_true['null_mean_tol']} (p={res_1a_true['p_tol']})")
    print(f"  All 3D (prism only):   exact={res_1a_nobar['obs_exact']}/{res_1a_nobar['n']}, <=1%={res_1a_nobar['obs_tol']}/{res_1a_nobar['n']}")
    print(f"  kusz3-W subset:        exact={res_1a_kuszW['obs_exact']}/{res_1a_kuszW['n']} ({res_1a_kuszW['pct_exact']}%), <=1%={res_1a_kuszW['obs_tol']}/{res_1a_kuszW['n']} ({res_1a_kuszW['pct_tol']}%), p={res_1a_kuszW['p_tol']}")
    if b3d_bar:
        nb_ex = sum(1 for a,b in zip(pb_nobar, rb_true) if a==b)
        wb_ex = sum(1 for a,b in zip(pb_true, rb_true) if a==b)
        print(f"  Batter bar-ta subset (n={len(b3d_bar)}): without={nb_ex}/{len(b3d_bar)} -> WITH={wb_ex}/{len(b3d_bar)}")
    if b3d_kab:
        nk_t = sum(1 for a,b in zip(pkab_no, rkab_true) if abs(a-b)/b <= 0.01)
        wk_t = sum(1 for a,b in zip(pkab_true, rkab_true) if abs(a-b)/b <= 0.01)
        wk_ex = sum(1 for a,b in zip(pkab_true, rkab_true) if a == b)
        print(f"  Sluice kab2-ku5 subset (n={len(b3d_kab)}): without <=1%={nk_t}/{len(b3d_kab)} -> WITH <=1%={wk_t}/{len(b3d_kab)} (exact={wk_ex}/{len(b3d_kab)})")

    kpns = [4, 6, 8, 10, 12, 15, 16, 20, 24, 30, 60]
    vdivs = [1, 2, 6, 10, 12, 60]
    grid_3d = []
    for kpn in kpns:
        for vd in vdivs:
            pr, rc = eval_3d_model(b3d, Fraction(kpn), Fraction(vd), use_bar=True)
            ex = sum(1 for a, b in zip(pr, rc) if a == b)
            t1 = sum(1 for a, b in zip(pr, rc) if abs(a - b) / b <= 0.01)
            prk, rck = eval_3d_model(b3d_kuszW, Fraction(kpn), Fraction(vd), use_bar=True)
            exk = sum(1 for a, b in zip(prk, rck) if a == b)
            t1k = sum(1 for a, b in zip(prk, rck) if abs(a - b) / b <= 0.01)
            grid_3d.append({"kusz3_per_ninda": kpn, "vdiv": vd, "exact_all": ex, "tol1_all": t1, "exact_kuszW": exk, "tol1_kuszW": t1k})
    grid_3d.sort(key=lambda x: (-x["tol1_all"], -x["exact_all"]))
    print("  Top 6 2D Blind Grid (kusz3_per_ninda, vdiv):", [(g["kusz3_per_ninda"], g["vdiv"], g["exact_all"], g["tol1_all"], g["exact_kuszW"]) for g in grid_3d[:6]])
    iso_row = [g for g in grid_3d if g["kusz3_per_ninda"] == 12 and g["vdiv"] == 12][0]
    print("  Isotropic cube (12, 12) negative control:", iso_row)

    misses_3d = []
    for b, pr, rc in zip(b3d, p_true, r_true):
        rel = float(abs(pr - rc) / rc)
        if rel > 0.01:
            misses_3d.append((b["pid"], float(pr), float(rc), round(100*rel, 2), b["dim_line"], b["vol_line"]))
    print(f"  3D misses (>1%): {len(misses_3d)} samples:", misses_3d[:6])

    # === EXP 1B: LABOR-NORM LAW ===
    blab = extract_labor_blocks(tablets)
    lab_tabs = sorted(set(b["pid"] for b in blab))
    print(f"\n=== EXP 1B: Statutory Excavation Labor-Norm ({len(blab)} clean blocks across {len(lab_tabs)} tablets) ===")
    p_lab = [b["V_sar"] * Fraction(60) / b["rate_gin2"] for b in blab]
    r_lab = [b["L_days"] for b in blab]
    res_1b_true = perm_mismatch_test(p_lab, r_lab, tol=0.01)
    print(f"  Labor-norm (60 gin2/sar): exact={res_1b_true['obs_exact']}/{res_1b_true['n']} ({res_1b_true['pct_exact']}%), <=1%={res_1b_true['obs_tol']}/{res_1b_true['n']} ({res_1b_true['pct_tol']}%), null={res_1b_true['null_mean_tol']} (p={res_1b_true['p_tol']})")

    gps_cands = [10, 12, 20, 24, 30, 36, 48, 50, 60, 72, 100, 120]
    sweep_1b = []
    for g in gps_cands:
        fg = Fraction(g)
        pr_g = []
        rc_g = []
        for b in blab:
            vs = parse_sahar_sar(b["vol_line"].split("gurusz")[0] if "gurusz" in b["vol_line"] else b["vol_line"], gin2_per_sar=fg) or b["V_sar"]
            ld = parse_labor_days(b["lab_line"], gin2_per_day=fg) or b["L_days"]
            pr_g.append(vs * fg / b["rate_gin2"])
            rc_g.append(ld)
        ex = sum(1 for a, b in zip(pr_g, rc_g) if a == b)
        t1 = sum(1 for a, b in zip(pr_g, rc_g) if abs(a - b) / b <= 0.01)
        sweep_1b.append({"gin2_per_sar": g, "exact": ex, "tol1": t1, "pct_tol1": round(100.0 * t1 / max(1, len(blab)), 2)})
    print("  1D Blind Sweep gin2_per_sar:", [(x["gin2_per_sar"], x["exact"], x["tol1"]) for x in sweep_1b])
    rate_dist = Counter(str(b["rate_gin2"]) for b in blab)
    rate_exact = Counter(str(b["rate_gin2"]) for b, p, r in zip(blab, p_lab, r_lab) if abs(p - r)/r <= 0.01)
    print("  Rate spectrum (all -> <=1%):", [(k, rate_dist[k], rate_exact[k]) for k, _ in rate_dist.most_common(12)])

    # === EXP 1C: BARLEY WAGE CHAIN ===
    bwage = extract_wage_blocks(tablets)
    wage_tabs = sorted(set(b["pid"] for b in bwage))
    print(f"\n=== EXP 1C: Hydraulic Labor->Barley Wage Chain ({len(bwage)} clean blocks across {len(wage_tabs)} tablets) ===")
    p_wg = [b["L_days"] * b["wage_sila3"] for b in bwage]
    r_wg = [b["barley_sila3"] for b in bwage]
    res_1c_true = perm_mismatch_test(p_wg, r_wg, tol=0.01)
    print(f"  Barley wage (10/60/300): exact={res_1c_true['obs_exact']}/{res_1c_true['n']} ({res_1c_true['pct_exact']}%), <=1%={res_1c_true['obs_tol']}/{res_1c_true['n']} ({res_1c_true['pct_tol']}%), null={res_1c_true['null_mean_tol']} (p={res_1c_true['p_tol']})")
    print("  Wage sources:", Counter(b["src_kind"] for b in bwage), "Wage rates (sila3/day):", Counter(str(b["wage_sila3"]) for b in bwage).most_common(8))

    cap_cands = [
        ("True Ur III (10,60,300)", 10, 60, 300),
        ("Old Akkadian (10,60,240)", 10, 60, 240),
        ("ED Lagash (6,36,144)", 6, 36, 144),
        ("Decimal (10,100,1000)", 10, 100, 1000),
        ("Sexagesimal (10,60,360)", 10, 60, 360),
        ("Duodecimal (12,72,288)", 12, 72, 288),
        ("Octal (8,64,256)", 8, 64, 256),
        ("Wrong Barig48 (8,48,240)", 8, 48, 240),
    ]
    sweep_1c = []
    for lbl, bn, bg, gr in cap_cands:
        ex, t1 = 0, 0
        for b in bwage:
            rec_c = parse_barley_sila3(b["sze_line"], Fraction(bn), Fraction(bg), Fraction(gr))
            if rec_c is None: continue
            pr = b["L_days"] * b["wage_sila3"]
            if pr == rec_c: ex += 1
            if abs(pr - rec_c) / rec_c <= 0.01: t1 += 1
        sweep_1c.append({"model": lbl, "ban2": bn, "barig": bg, "gur": gr, "exact": ex, "tol1": t1, "pct_tol1": round(100.0 * t1 / max(1, len(bwage)), 2)})
    print("  Blind Capacity Hierarchy Sweep:", [(x["model"], x["exact"], x["tol1"]) for x in sweep_1c])

    out_json = {
        "data_hashes": hashes,
        "n_unique_tablets": len(tablets),
        "exp1a_3d_volume": {
            "n_blocks": len(b3d), "n_tablets": len(b3d_tabs),
            "n_kusz3_W": len(b3d_kuszW), "n_batter_bar": len(b3d_bar),
            "true_with_batter": res_1a_true,
            "true_no_batter": res_1a_nobar,
            "kusz3_W_subset": res_1a_kuszW,
            "batter_subset": {
                "n": len(b3d_bar),
                "without_batter_exact": sum(1 for a, b in zip(pb_nobar, rb_true) if a == b) if b3d_bar else 0,
                "with_batter_exact": sum(1 for a, b in zip(pb_true, rb_true) if a == b) if b3d_bar else 0,
            },
            "kab2ku5_subset": {
                "n": len(b3d_kab),
                "without_tol1": sum(1 for a, b in zip(pkab_no, rkab_true) if abs(a - b) / b <= 0.01) if b3d_kab else 0,
                "with_tol1": sum(1 for a, b in zip(pkab_true, rkab_true) if abs(a - b) / b <= 0.01) if b3d_kab else 0,
                "with_exact": sum(1 for a, b in zip(pkab_true, rkab_true) if a == b) if b3d_kab else 0,
            },
            "blind_2d_grid_top10": grid_3d[:10],
            "isotropic_control_12_12": iso_row,
            "full_2d_grid": grid_3d,
        },
        "exp1b_labor_norm": {
            "n_blocks": len(blab), "n_tablets": len(lab_tabs),
            "true_60": res_1b_true,
            "blind_1d_sweep": sweep_1b,
            "rate_spectrum": [{"rate_gin2": k, "n": rate_dist[k], "n_match_1pct": rate_exact[k]} for k, _ in rate_dist.most_common()],
        },
        "exp1c_barley_wage": {
            "n_blocks": len(bwage), "n_tablets": len(wage_tabs),
            "true_ur3": res_1c_true,
            "src_counts": dict(Counter(b["src_kind"] for b in bwage)),
            "wage_spectrum": dict(Counter(str(b["wage_sila3"]) for b in bwage)),
            "blind_capacity_sweep": sweep_1c,
        },
    }
    json_path = os.path.join(args.out_dir, "ur3_3d_earthwork_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(out_json, f, indent=2, ensure_ascii=False)

    csv_path = os.path.join(args.out_dir, "ur3_3d_earthwork_blocks.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["stage", "tablet", "param1", "param2", "param3", "pred", "recorded", "rel_err_pct", "exact"])
        for b, pr, rc in zip(b3d, p_true, r_true):
            rel = 100.0 * float(abs(pr - rc) / rc)
            w.writerow(["3D_vol", b["pid"], float(b["L_ninda"]), float(b["W_ninda"]), float(b["H_kusz3"]), round(float(pr), 4), round(float(rc), 4), round(rel, 3), pr == rc])
        for b, pr, rc in zip(blab, p_lab, r_lab):
            rel = 100.0 * float(abs(pr - rc) / rc)
            w.writerow(["Labor_norm", b["pid"], float(b["V_sar"]), float(b["rate_gin2"]), "", round(float(pr), 4), round(float(rc), 4), round(rel, 3), pr == rc])
        for b, pr, rc in zip(bwage, p_wg, r_wg):
            rel = 100.0 * float(abs(pr - rc) / rc)
            w.writerow(["Barley_wage", b["pid"], float(b["L_days"]), float(b["wage_sila3"]), b["src_kind"], round(float(pr), 4), round(float(rc), 4), round(rel, 3), pr == rc])

    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8))

    ax = axes[0]
    mat = np.zeros((len(vdivs), len(kpns)))
    gmap = {(g["kusz3_per_ninda"], g["vdiv"]): 100.0 * g["tol1_all"] / max(1, len(b3d)) for g in grid_3d}
    for i, vd in enumerate(vdivs):
        for j, kpn in enumerate(kpns):
            mat[i, j] = gmap[(kpn, vd)]
    im = ax.imshow(mat, aspect="auto", cmap="YlOrRd", vmin=0, vmax=100)
    ax.set_xticks(range(len(kpns))); ax.set_xticklabels([str(x) for x in kpns], fontsize=8)
    ax.set_yticks(range(len(vdivs))); ax.set_yticklabels([f"{v}" + (" (Aniso)" if v==1 else " (Iso)" if v==12 else "") for v in vdivs], fontsize=8)
    ax.set_xlabel("Horizontal Cubits / Rod (kusz3 per ninda)", fontsize=8.5)
    ax.set_ylabel("Vertical Volume Divisor (vdiv)", fontsize=8.5)
    for i, vd in enumerate(vdivs):
        for j, kpn in enumerate(kpns):
            val = mat[i, j]
            if val >= 15 or (kpn == 12 and vd == 12):
                ax.text(j, i, f"{val:.0f}%", ha="center", va="center",
                        color="white" if val > 55 else "black", fontsize=7.2, fontweight="bold")
    ax.set_title(f"A. Zero-Prior 3D Volume Inversion (n={len(b3d)})\nAnisotropic (12,1): {res_1a_true['pct_tol']:.1f}% vs Isotropic: {100*iso_row['tol1_all']/max(1,len(b3d)):.1f}%", fontsize=9.0, fontweight="bold")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Match <=1% (%)")

    ax = axes[1]
    xs = np.arange(len(sweep_1b))
    ys = [x["pct_tol1"] for x in sweep_1b]
    cols = ["#d62728" if x["gin2_per_sar"] == 60 else "#6baed6" for x in sweep_1b]
    ax.bar(xs, ys, color=cols, width=0.68, alpha=0.9)
    for i, x in enumerate(sweep_1b):
        if x["pct_tol1"] >= 5 or x["gin2_per_sar"] == 60:
            ax.text(i, x["pct_tol1"] + 1.5, f"{x['pct_tol1']:.0f}%", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
    ax.axhline(100.0 * res_1b_true["null_mean_tol"] / max(1, len(blab)), color="black", ls="--", lw=1.0, label=f"1,000x Null ({100*res_1b_true['null_mean_tol']/max(1,len(blab)):.1f}%)")
    ax.set_xticks(xs); ax.set_xticklabels([str(x["gin2_per_sar"]) for x in sweep_1b], fontsize=8)
    ax.set_ylim(0, 108)
    ax.set_xlabel("Candidate Sub-Units per Volume-Sar (gin2 / sar)", fontsize=8.5)
    ax.set_ylabel("Labor-Norm Match <=1% (%)", fontsize=8.5)
    ax.set_title(f"B. Excavation Labor Law: L = V*K / r (n={len(blab)})\nUnique Spike at K=60 ({res_1b_true['obs_tol']}/{len(blab)}, p={res_1b_true['p_tol']:.3f})", fontsize=9.0, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.8, loc="upper left")
    ax.grid(axis="y", alpha=0.25)

    ax = axes[2]
    yc = np.arange(len(sweep_1c))
    vals_c = [x["pct_tol1"] for x in sweep_1c]
    cols_c = ["#2ca02c" if "True Ur III" in x["model"] else "#9ecae1" for x in sweep_1c]
    ax.barh(yc, vals_c, color=cols_c, height=0.65, alpha=0.9)
    for i, x in enumerate(sweep_1c):
        ax.text(x["pct_tol1"] + 1.2, i, f"{x['tol1']}/{len(bwage)} ({x['pct_tol1']:.0f}%)", va="center", ha="left", fontsize=7.3, fontweight="bold")
    ax.axvline(100.0 * res_1c_true["null_mean_tol"] / max(1, len(bwage)), color="black", ls="--", lw=1.0, label=f"1,000x Null ({100*res_1c_true['null_mean_tol']/max(1,len(bwage)):.1f}%)")
    ax.set_yticks(yc); ax.set_yticklabels([x["model"] for x in sweep_1c], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(0, 122)
    ax.set_xlabel("Barley Wage Match <=1% (%)", fontsize=8.5)
    ax.set_title(f"C. Stage-3 Barley Wage Chain (n={len(bwage)})\nUr III (10,60,300) vs Old Akkadian/ED/Wrong Bases", fontsize=9.0, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.6, loc="lower right")
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    fig_path = os.path.join(args.out_dir, "fig1_ur3_3d_earthwork_volume_labor.png")
    plt.savefig(fig_path, dpi=180)
    plt.close()
    print(f"\nSaved {json_path}, {csv_path}, {fig_path}")

if __name__ == "__main__":
    main()
