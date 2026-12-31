#!/usr/bin/env python3
"""
Pillar 1 (Route B Round 2): Proto-Elamite Generalized Multi-Commodity & Cross-Face
Continuation ILP, @top Edge-Mark Epigraphic Audit, and Individual Cylinder-Seal
Scribal Fingerprinting (Strictly Controlled Within Institution M157).
===================================================================================
Advances Route B Round 1 (50dc) along three orthogonal fronts:
  Exp 1A: Generalized multi-row & cross-face accounting ILP across all 1,597 CDLI
          Proto-Elamite tablets:
          (i)   Topology I: Cross-face multi-column continuation
                (@obverse + @reverse @column 1 -> @reverse @column 2) across all 61
                multi-column reverse tablets (exact, commodity-tag-grouped, single-gap
                restoration, and #/?-soft single-token repair);
          (ii)  Topology II: Multi-row reverse conservation & exact partition /
                commodity-tag / grooved-register (@b/@c) grouping across all 143
                multi-row reverse tablets;
          (iii) Strict negative controls: 1,000x random obverse-reverse mismatch,
                wrong-radix (Octal_8 / Duodec_12), and clean-vs-#/? edit specificity.
  Exp 1B: @top 1(N34) (n=92) vs @top 2(N01) (n=19) edge-mark functional decipherment:
          proves non-arithmetic archival tag status on reconciled tablets and tests
          institutional (M157), metrological (N39 vs N23), cylinder-seal, and physical
          correlates via Fisher exact & 1,000x permutation controls.
  Exp 1C: True individual cylinder-seal scribal/official fingerprinting across 93
          PES-sealed tablets (10 repeated physical seals spanning 39 tablets):
          (i)   Global same-seal vs different-seal clustering on header, non-header
                body M-sign Jaccard, raw & line-count-residualized 3D clay geometry
                (1,000x seal-label permutation null);
          (ii)  Strict within-institution stratification (header == M157 ONLY, eliminating
                institutional confounding: PES0329 vs PES0334 vs PES0182 vs other M157
                seals), plus leave-one-out seal classification (body M + 3D geometry).

Usage:
  python pe_multi_commodity_ilp_and_seal_fingerprints.py --datadir .local-data --outdir .
  python pe_multi_commodity_ilp_and_seal_fingerprints.py --download --outdir .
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
import urllib.request
from fractions import Fraction

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu


URLS = {
    "proto_elamite.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000",
    "proto_elamite_catalog.csv": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=csv&limit=2000",
}

SYSTEMS = {
    "D": {
        "N01": Fraction(1), "N14": Fraction(10), "N23": Fraction(100),
        "N51": Fraction(1000), "N51G": Fraction(1000), "N54G": Fraction(5000), "N54": Fraction(10000),
    },
    "S": {
        "N01": Fraction(1), "N14": Fraction(10), "N34": Fraction(60),
        "N48": Fraction(600), "N45": Fraction(3600),
    },
    "B": {
        "N01": Fraction(1), "N14": Fraction(10), "N34": Fraction(60),
        "N45": Fraction(120), "N48": Fraction(1200),
    },
    "C": {
        "N30E": Fraction(1, 120), "N30D": Fraction(1, 60), "N30C": Fraction(1, 30),
        "N24": Fraction(1, 10), "N39B": Fraction(1, 5), "N01": Fraction(1),
        "N14": Fraction(6), "N45": Fraction(60), "N34": Fraction(180),
        "N48": Fraction(1800), "N46": Fraction(10800),
    },
}

WRONG_SYSTEMS = {
    "Octal_8": {
        "N30E": Fraction(1, 64), "N30D": Fraction(1, 32), "N30C": Fraction(1, 16),
        "N24": Fraction(1, 8), "N39B": Fraction(1, 4),
        "N01": Fraction(1), "N14": Fraction(8), "N23": Fraction(64),
        "N34": Fraction(64), "N45": Fraction(512), "N48": Fraction(512), "N51": Fraction(512),
    },
    "Duodec_12": {
        "N30E": Fraction(1, 144), "N30D": Fraction(1, 72), "N30C": Fraction(1, 36),
        "N24": Fraction(1, 12), "N39B": Fraction(1, 6),
        "N01": Fraction(1), "N14": Fraction(12), "N23": Fraction(144),
        "N34": Fraction(144), "N45": Fraction(1728), "N48": Fraction(1728), "N51": Fraction(1728),
    },
}

CANON_ORDER = {
    "D": [("N54", Fraction(10000)), ("N54G", Fraction(5000)), ("N51", Fraction(1000)),
          ("N23", Fraction(100)), ("N14", Fraction(10)), ("N01", Fraction(1))],
    "S": [("N45", Fraction(3600)), ("N48", Fraction(600)), ("N34", Fraction(60)),
          ("N14", Fraction(10)), ("N01", Fraction(1))],
    "B": [("N48", Fraction(1200)), ("N45", Fraction(120)), ("N34", Fraction(60)),
          ("N14", Fraction(10)), ("N01", Fraction(1))],
    "C": [("N46", Fraction(10800)), ("N48", Fraction(1800)), ("N34", Fraction(180)),
          ("N45", Fraction(60)), ("N14", Fraction(6)), ("N01", Fraction(1)),
          ("N39B", Fraction(1, 5)), ("N24", Fraction(1, 10)),
          ("N30C", Fraction(1, 30)), ("N30D", Fraction(1, 60)), ("N30E", Fraction(1, 120))],
}


def ensure_data(datadir: str, download: bool):
    os.makedirs(datadir, exist_ok=True)
    meta = {}
    for fn, url in URLS.items():
        p = os.path.join(datadir, fn)
        if not os.path.exists(p):
            if not download:
                raise FileNotFoundError(f"Missing {p}; pass --download")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(p, "wb").write(r.read())
        raw = open(p, "rb").read()
        meta[fn] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
    return meta


def norm_num(sign: str) -> str:
    s = re.sub(r"@[a-z0-9]+", "", sign)
    return "N01" if s == "N02" else s


def canonical_str(val: Fraction, sysname: str) -> str:
    if val < 0:
        return "NEG"
    if val == 0:
        return "0"
    rem = val
    parts = []
    for sym, u in CANON_ORDER[sysname]:
        k = int(rem // u)
        if k > 0:
            parts.append(f"{k}({sym})")
            rem -= k * u
    if rem != 0:
        return f"NON_CANON({rem})"
    return " ".join(parts)


def parse_line(line: str):
    """Parse one ATF content line: commodity base M-sign, tokens, gap/damage flags, groove flag."""
    m_part = line.split(",", 1)[0] if "," in line else line
    ms = re.findall(r"M\d+", m_part)
    comm = ms[-1] if ms else None
    toks = re.findall(r"(\d+|n)\((N\d+[A-Z0-9~a-z@]*)\)([#?!]*)", line)
    has_gap = any(c == "n" for c, _, _ in toks) or bool(re.search(r"\[[^\]]*\(N|,\s*\[\.\.\.\]", line))
    has_dmg = any(bool(f) for _, _, f in toks)
    has_groove = any(("@b" in s or "@c" in s) for _, s, _ in toks)
    return {
        "raw": line.strip(),
        "comm": comm,
        "all_m": set(ms),
        "toks": toks,
        "has_gap": has_gap,
        "has_dmg": has_dmg,
        "has_groove": has_groove,
    }


def eval_toks(toks, sys_dict):
    if not toks:
        return None
    v = Fraction(0)
    for c, s, _ in toks:
        if c == "n":
            return None
        ns = norm_num(s)
        if ns not in sys_dict:
            return None
        v += int(c) * sys_dict[ns]
    return v


def parse_tablets(atf_path: str, cat_path: str):
    cat = {}
    with open(cat_path, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            aid = r.get("artifact_id", "").strip()
            pid = "P" + aid.zfill(6) if aid.isdigit() else aid
            cat[pid] = r

    text = open(atf_path, encoding="utf-8").read()
    raw_tabs = [t for t in re.split(r"(?=^&P\d+)", text, flags=re.M) if t.strip().startswith("&P")]
    tablets = []
    for raw in raw_tabs:
        m = re.match(r"^&(P\d+)\s*=\s*(.+)", raw)
        if not m:
            continue
        pid, desig = m.group(1), m.group(2).strip()
        lines = raw.splitlines()
        # Explicit # header or fallback line 1
        hdr_explicit = ""
        hdr_any = ""
        for i, l in enumerate(lines):
            if "# header" in l and i > 0:
                ms = re.findall(r"M\d+", lines[i - 1])
                if ms:
                    hdr_explicit = ms[0]
                    hdr_any = ms[0]
                break
        if not hdr_any:
            for l in lines:
                if l.startswith("1."):
                    ms = re.findall(r"M\d+", l)
                    if ms:
                        hdr_any = ms[0]
                    break
        # Sections
        secs = {}
        cur_sec = None
        for l in lines:
            sm = re.match(r"^@(obverse|reverse|top|bottom|left|right|edge)\b", l)
            if sm:
                cur_sec = sm.group(1)
                secs.setdefault(cur_sec, [])
                continue
            if cur_sec is not None:
                secs[cur_sec].append(l)

        obv_lines = [parse_line(l) for l in secs.get("obverse", []) if re.match(r"^\d+[a-z]*\.", l)]
        rev_raw = secs.get("reverse", [])
        rev_lines = [parse_line(l) for l in rev_raw if re.match(r"^\d+[a-z]*\.", l)]
        # Parse reverse columns if present
        rev_cols = {}
        cur_col = 1
        for l in rev_raw:
            cm = re.match(r"^@column (\d+)", l)
            if cm:
                cur_col = int(cm.group(1))
                rev_cols.setdefault(cur_col, [])
            elif re.match(r"^\d+[a-z]*\.", l):
                rev_cols.setdefault(cur_col, []).append(parse_line(l))

        # Top/edge marker
        top_mark = "NONE"
        for ek in ("top", "edge", "left", "right", "bottom"):
            if ek in secs:
                etoks = []
                for l in secs[ek]:
                    if re.match(r"^\d+[a-z]*\.", l):
                        etoks += re.findall(r"(?:\d+|n)\(N\d+[A-Z0-9~a-z@]*\)", l)
                if etoks and ek == "top":
                    top_mark = " ".join(etoks)
                    break

        seals = sorted(set(re.findall(r"PES\d+", raw)))
        has_any_seal = bool(seals) or ("$ seal" in raw)
        body_m = set(re.findall(r"M\d+", raw))
        if hdr_any:
            body_m.discard(hdr_any)

        cr = cat.get(pid, {})
        def pf(k):
            v = cr.get(k, "").strip()
            try:
                fv = float(v)
                return fv if fv > 0 else None
            except Exception:
                return None

        tablets.append({
            "pid": pid,
            "desig": desig,
            "raw": raw,
            "hdr_explicit": hdr_explicit,
            "hdr": hdr_any,
            "obv": obv_lines,
            "rev": rev_lines,
            "rev_cols": rev_cols,
            "top_mark": top_mark,
            "seals": seals,
            "has_any_seal": has_any_seal,
            "body_m": body_m,
            "has_n39": "N39" in raw,
            "has_n23": "N23" in raw,
            "has_groove": ("@b" in raw or "@c" in raw),
            "n_lines": len(obv_lines) + len(rev_lines),
            "provenience": cr.get("provenience", "").strip(),
            "museum_no": cr.get("museum_no", "").strip(),
            "height": pf("height"),
            "width": pf("width"),
            "thickness": pf("thickness"),
        })
    return tablets


def solve_exact_partition_dp(items, targets):
    """Exact subset-partition ILP (DP/backtracking) assigning every item to one target bucket."""
    n = len(items)
    m = len(targets)
    if sum(items) != sum(targets) or n < m or n > 24 or m > 6:
        return None
    # Sort descending for fast pruning
    order = sorted(range(n), key=lambda i: -items[i])
    rem = list(targets)
    assign = [-1] * n
    steps = [0]

    def dfs(k):
        steps[0] += 1
        if steps[0] > 40000:
            return False
        if k == n:
            return all(r == 0 for r in rem)
        idx = order[k]
        val = items[idx]
        seen_rem = set()
        for b in range(m):
            if rem[b] >= val and rem[b] not in seen_rem:
                seen_rem.add(rem[b])
                rem[b] -= val
                assign[idx] = b
                if dfs(k + 1):
                    return True
                rem[b] += val
                assign[idx] = -1
        return False

    return assign if dfs(0) else None


def run_exp1a(tablets, rng):
    """
    Exp 1A: Generalized Multi-Commodity & Cross-Face Continuation ILP + Soft #/? Repair.
      - Topology I: @obverse + @reverse @column 1 -> @reverse @column 2 continuation totals
        (exact sum, #/?-soft repair, and per-commodity multi-row & gap restoration)
      - Topology II: Multi-row reverse total conservation & exact subset/commodity/register
        partition (143 multi-row reverse tablets, including #/?-flagged numeric rows!)
      - Negative controls: 1,000x random obverse-reverse mismatch, wrong radices, clean-vs-#/? specificity.
    """
    # --- Topology I: Multi-column reverse continuation (61 tablets with @column 1 & @column 2) ---
    col2_pool = []
    for t in tablets:
        if 1 in t["rev_cols"] and 2 in t["rev_cols"]:
            on = [x for x in t["obv"] if x["toks"]]
            c1 = [x for x in t["rev_cols"][1] if x["toks"]]
            c2 = [x for x in t["rev_cols"][2] if x["toks"]]
            if on and c1 and c2:
                col2_pool.append((t, on, c1, c2))

    col2_complete = [(t, on, c1, c2) for t, on, c1, c2 in col2_pool
                     if not any(x["has_gap"] for x in on + c1 + c2)]

    cont_exact = []
    cont_soft_dmg = []
    cont_soft_clean = []
    cont_wrong_exact = {ws: 0 for ws in WRONG_SYSTEMS}

    for t, on, c1, c2 in col2_complete:
        matched_sys = []
        for sn, sd in SYSTEMS.items():
            vo = [eval_toks(x["toks"], sd) for x in on]
            v1 = [eval_toks(x["toks"], sd) for x in c1]
            v2 = [eval_toks(x["toks"], sd) for x in c2]
            if all(v is not None for v in vo + v1 + v2):
                if sum(vo) + sum(v1) == sum(v2):
                    matched_sys.append((sn, float(sum(vo)), float(sum(v1)), float(sum(v2))))
        if matched_sys:
            cont_exact.append({
                "pid": t["pid"], "desig": t["desig"], "topology": "obv+rev_col1=rev_col2",
                "systems": [x[0] for x in matched_sys],
                "obv_sum": matched_sys[0][1], "col1_sum": matched_sys[0][2], "col2_sum": matched_sys[0][3],
                "n_obv": len(on), "n_c1": len(c1), "n_c2": len(c2),
            })
        else:
            # Test #/?-soft repair vs clean-token repair (radius +/-1..3)
            for sn, sd in SYSTEMS.items():
                vo = [eval_toks(x["toks"], sd) for x in on]
                v1 = [eval_toks(x["toks"], sd) for x in c1]
                v2 = [eval_toks(x["toks"], sd) for x in c2]
                if not all(v is not None for v in vo + v1 + v2):
                    continue
                diff = sum(v2) - (sum(vo) + sum(v1))
                found_dmg, found_cln = None, None
                for side, lst in [("obv_c1", on + c1), ("c2", c2)]:
                    sgn = 1 if side == "obv_c1" else -1
                    for x in lst:
                        for c, s, f in x["toks"]:
                            u = sd.get(norm_num(s))
                            if u and diff % u == 0:
                                delta = int(diff / u) * sgn
                                if 1 <= abs(delta) <= 3 and int(c) + delta >= 0:
                                    desc = f"{side}:{c}({s}){f}->{int(c)+delta}({s})"
                                    if f and found_dmg is None:
                                        found_dmg = (sn, desc, float(sum(v2)))
                                    elif (not f) and found_cln is None:
                                        found_cln = (sn, desc, float(sum(v2)))
                if found_dmg:
                    cont_soft_dmg.append({"pid": t["pid"], "desig": t["desig"], "sys": found_dmg[0], "fix": found_dmg[1], "total": found_dmg[2]})
                    break
                if found_cln:
                    cont_soft_clean.append({"pid": t["pid"], "desig": t["desig"], "sys": found_cln[0], "fix": found_cln[1], "total": found_cln[2]})
                    break

        for ws, wd in WRONG_SYSTEMS.items():
            vo = [eval_toks(x["toks"], wd) for x in on]
            v1 = [eval_toks(x["toks"], wd) for x in c1]
            v2 = [eval_toks(x["toks"], wd) for x in c2]
            if all(v is not None for v in vo + v1 + v2) and sum(vo) + sum(v1) == sum(v2):
                cont_wrong_exact[ws] += 1

    # 1,000x mismatch permutation for Topology I
    cont_null = []
    n_c2c = len(col2_complete)
    for _ in range(1000):
        perm = list(range(n_c2c))
        rng.shuffle(perm)
        hits = 0
        for i, (_, on, c1, _) in enumerate(col2_complete):
            c2 = col2_complete[perm[i]][3]
            for sn, sd in SYSTEMS.items():
                vo = [eval_toks(x["toks"], sd) for x in on]
                v1 = [eval_toks(x["toks"], sd) for x in c1]
                v2 = [eval_toks(x["toks"], sd) for x in c2]
                if all(v is not None for v in vo + v1 + v2) and sum(vo) + sum(v1) == sum(v2):
                    hits += 1
                    break
        cont_null.append(hits)

    # Also inspect multi-commodity per-tag continuation tablets WITH gaps (e.g., P008689, P008310)
    col2_commodity_audits = []
    for t, on, c1, c2 in col2_pool:
        if len(c2) < 2:
            continue
        # Match reverse col2 rows to obv+col1 lines by base M-sign commodity tag
        all_entries = on + c1
        # include gap lines from obv + rev_col1 as well!
        all_entries_with_gaps = [x for x in t["obv"] + t["rev_cols"][1] if x["toks"] or x["has_gap"]]
        c2_all = [x for x in t["rev_cols"][2] if x["toks"]]
        comm_rows = []
        for rx in c2_all:
            rc = rx["comm"]
            if not rc:
                continue
            matched_e = [e for e in all_entries_with_gaps if e["comm"] == rc]
            if not matched_e:
                continue
            n_gaps = sum(1 for e in matched_e if e["has_gap"] or not e["toks"])
            for sn in ["D", "C", "S", "B"]:
                rv = eval_toks(rx["toks"], SYSTEMS[sn])
                if rv is None:
                    continue
                known_vals = [eval_toks(e["toks"], SYSTEMS[sn]) for e in matched_e if not e["has_gap"] and e["toks"]]
                if any(v is None for v in known_vals):
                    continue
                s_known = sum(known_vals, Fraction(0))
                if n_gaps == 0 and s_known == rv:
                    comm_rows.append({"comm": rc, "status": "EXACT", "sys": sn, "n_items": len(matched_e), "total": float(rv)})
                    break
                elif n_gaps == 1 and rv > s_known:
                    rem = rv - s_known
                    comm_rows.append({"comm": rc, "status": "GAP_RESTORED", "sys": sn, "n_items": len(matched_e),
                                      "known_sum": float(s_known), "total": float(rv),
                                      "restored_val": float(rem), "restored_str": canonical_str(rem, sn)})
                    break
        if len(comm_rows) >= 2:
            col2_commodity_audits.append({
                "pid": t["pid"], "desig": t["desig"], "n_c2_rows": len(c2_all),
                "n_matched_commodities": len(comm_rows), "commodities": comm_rows,
            })

    # --- Topology II: All multi-row reverse tablets (>=2 numeric obv, >=2 numeric rev, no gaps) ---
    # Note: Unlike Round 1's strict clean filter, we INCLUDE tablets with #/? marks (no [...] gaps)
    # and distinguish exact partition vs sum conservation vs commodity-tag / grooved-register decomposition!
    mr_pool = []
    for t in tablets:
        on = [x for x in t["obv"] if x["toks"]]
        rn = [x for x in t["rev"] if x["toks"]]
        # exclude col2 continuation tablets already handled in Topology I
        if 2 in t["rev_cols"] and any(x["toks"] for x in t["rev_cols"][2]):
            continue
        if len(on) >= 2 and len(rn) >= 2:
            if not any(x["has_gap"] for x in on + rn):
                mr_pool.append((t, on, rn))

    mr_exact_part = []
    mr_sum_only = []
    mr_wrong_part = {ws: 0 for ws in WRONG_SYSTEMS}
    for t, on, rn in mr_pool:
        solved = None
        sum_hit = None
        # Also allow heterogeneous systems per reverse row (like P008844: D+C) OR single system
        for sn, sd in SYSTEMS.items():
            vo = [eval_toks(x["toks"], sd) for x in on]
            vr = [eval_toks(x["toks"], sd) for x in rn]
            if all(v is not None and v > 0 for v in vo + vr):
                if sum(vo) == sum(vr):
                    sum_hit = (sn, [float(v) for v in vr], float(sum(vo)))
                    assign = solve_exact_partition_dp(vo, vr)
                    if assign is not None:
                        # Check whether partition aligns with commodity tags or groove registers!
                        comm_match = 0
                        for b, rx in enumerate(rn):
                            if rx["comm"] and all(on[i]["comm"] == rx["comm"] for i, a in enumerate(assign) if a == b):
                                comm_match += 1
                        has_reg = any(rx["has_groove"] for rx in rn) and any(not rx["has_groove"] for rx in rn)
                        solved = {
                            "pid": t["pid"], "desig": t["desig"], "sys": sn,
                            "n_obv": len(on), "n_rev": len(rn),
                            "rev_totals": [float(v) for v in vr], "grand_sum": float(sum(vo)),
                            "has_dmg": any(x["has_dmg"] for x in on + rn),
                            "comm_aligned_buckets": comm_match,
                            "has_grooved_register_split": has_reg,
                            "assignment": assign,
                        }
                        break
        # If single-system failed, check mixed-system exact partition (e.g. D+C on P008844)
        if solved is None and len(rn) <= 3 and len(on) <= 14:
            # try assigning each reverse row a system in {D, C, S}
            from itertools import product
            for r_syss in product(["C", "D", "S"], repeat=len(rn)):
                if len(set(r_syss)) == 1:
                    continue
                vr = [eval_toks(rn[b]["toks"], SYSTEMS[r_syss[b]]) for b in range(len(rn))]
                if any(v is None or v <= 0 for v in vr):
                    continue
                # Backtrack: each obv line can go into bucket b if valid in r_syss[b]
                rem = list(vr)
                assign = [-1] * len(on)
                opts = [[eval_toks(ox["toks"], SYSTEMS[r_syss[b]]) for b in range(len(rn))] for ox in on]
                steps = [0]
                def dfs_mix(k):
                    steps[0] += 1
                    if steps[0] > 20000:
                        return False
                    if k == len(on):
                        return all(r == 0 for r in rem)
                    for b in range(len(rn)):
                        v = opts[k][b]
                        if v is not None and rem[b] >= v:
                            rem[b] -= v
                            assign[k] = b
                            if dfs_mix(k + 1):
                                return True
                            rem[b] += v
                            assign[k] = -1
                    return False
                if dfs_mix(0):
                    solved = {
                        "pid": t["pid"], "desig": t["desig"], "sys": "+".join(r_syss),
                        "n_obv": len(on), "n_rev": len(rn),
                        "rev_totals": [float(v) for v in vr], "grand_sum": float(sum(vr)),
                        "has_dmg": any(x["has_dmg"] for x in on + rn),
                        "comm_aligned_buckets": 0,
                        "has_grooved_register_split": False,
                        "assignment": assign,
                    }
                    break
        if solved is not None:
            mr_exact_part.append(solved)
        elif sum_hit is not None:
            mr_sum_only.append({"pid": t["pid"], "desig": t["desig"], "sys": sum_hit[0], "rev_totals": sum_hit[1], "grand_sum": sum_hit[2]})

        for ws, wd in WRONG_SYSTEMS.items():
            vo = [eval_toks(x["toks"], wd) for x in on]
            vr = [eval_toks(x["toks"], wd) for x in rn]
            if all(v is not None and v > 0 for v in vo + vr) and sum(vo) == sum(vr):
                if solve_exact_partition_dp(vo, vr) is not None:
                    mr_wrong_part[ws] += 1

    # 1,000x mismatch permutation for Topology II (exact single-system partition)
    mr_null_part = []
    mr_null_sum = []
    n_mr = len(mr_pool)
    # Pre-evaluate per system for speed
    mr_obv_vals = {sn: [[eval_toks(x["toks"], sd) for x in on] for _, on, _ in mr_pool] for sn, sd in SYSTEMS.items()}
    mr_rev_vals = {sn: [[eval_toks(x["toks"], sd) for x in rn] for _, _, rn in mr_pool] for sn, sd in SYSTEMS.items()}
    for _ in range(1000):
        perm = list(range(n_mr))
        rng.shuffle(perm)
        hs, hp = 0, 0
        for i in range(n_mr):
            j = perm[i]
            matched_s = False
            matched_p = False
            for sn in SYSTEMS:
                vo = mr_obv_vals[sn][i]
                vr = mr_rev_vals[sn][j]
                if all(v is not None and v > 0 for v in vo + vr) and sum(vo) == sum(vr):
                    matched_s = True
                    if solve_exact_partition_dp(vo, vr) is not None:
                        matched_p = True
                        break
            if matched_s: hs += 1
            if matched_p: hp += 1
        mr_null_sum.append(hs)
        mr_null_part.append(hp)

    n_mr_single = sum(1 for x in mr_exact_part if "+" not in x["sys"])
    p_cont = (1 + sum(1 for x in cont_null if x >= len(cont_exact))) / (len(cont_null) + 1)
    p_mr_part = (1 + sum(1 for x in mr_null_part if x >= n_mr_single)) / (len(mr_null_part) + 1)
    p_mr_sum = (1 + sum(1 for x in mr_null_sum if x >= n_mr_single + len(mr_sum_only))) / (len(mr_null_sum) + 1)

    return {
        "topology_I_col2_continuation": {
            "total_col2_tablets": len(col2_pool),
            "complete_col2_tablets": n_c2c,
            "exact_hits": len(cont_exact),
            "exact_list": cont_exact,
            "soft_dmg_repairs": cont_soft_dmg,
            "soft_clean_repairs": cont_soft_clean,
            "wrong_radix_exact": cont_wrong_exact,
            "null_1000x_mean": float(np.mean(cont_null)),
            "null_1000x_max": int(max(cont_null)),
            "p_value": p_cont,
            "multi_commodity_gap_audits": col2_commodity_audits,
        },
        "topology_II_multirow_partition": {
            "total_multirow_no_gap_tablets": n_mr,
            "exact_partition_total": len(mr_exact_part),
            "exact_partition_single_sys": n_mr_single,
            "exact_partition_mixed_sys": len(mr_exact_part) - n_mr_single,
            "sum_conservation_only": len(mr_sum_only),
            "exact_partition_list": mr_exact_part,
            "sum_only_list": mr_sum_only,
            "wrong_radix_partition": mr_wrong_part,
            "null_1000x_part_mean": float(np.mean(mr_null_part)),
            "null_1000x_part_max": int(max(mr_null_part)),
            "p_value_part": p_mr_part,
            "null_1000x_sum_mean": float(np.mean(mr_null_sum)),
            "p_value_sum": p_mr_sum,
        },
    }


def run_exp1b(tablets):
    """
    Exp 1B: @top 1(N34) vs @top 2(N01) Edge-Mark Epigraphic Functional Decipherment.
      (i)  Arithmetic participation test on clean Tier-1 single-total reconciled tablets:
           does @top 1(N34) or 2(N01) enter the arithmetic sum, or is it 100% outside?
      (ii) Institutional (M157), metrological (N39 capacity vs N23 decimal), cylinder-seal,
           line-count, and 3D physical dimension correlates (Fisher exact & Mann-Whitney U).
    """
    # Identify single-total reconciled tablets (Tier 1, no gaps)
    rec_with_top = []
    unrec_fixed_by_top = []
    for t in tablets:
        if t["top_mark"] not in ("1(N34)", "2(N01)"):
            continue
        on = [x for x in t["obv"] if x["toks"]]
        rn = [x for x in t["rev"] if x["toks"]]
        if len(on) >= 2 and len(rn) == 1 and not any(x["has_gap"] for x in on + rn):
            top_toks = re.findall(r"(\d+)\((N\d+)\)()", t["top_mark"])
            exact_without = []
            exact_with = []
            for sn, sd in SYSTEMS.items():
                vo = [eval_toks(x["toks"], sd) for x in on]
                vr = eval_toks(rn[0]["toks"], sd)
                vt = eval_toks(top_toks, sd)
                if all(v is not None for v in vo) and vr is not None:
                    so = sum(vo)
                    if so == vr:
                        exact_without.append((sn, float(so)))
                    elif vt is not None and (so + vt == vr or so == vr + vt):
                        exact_with.append((sn, float(so), float(vr), float(vt)))
            if exact_without:
                rec_with_top.append({"pid": t["pid"], "top_mark": t["top_mark"], "hdr": t["hdr"], "sys": exact_without[0][0], "sum": exact_without[0][1]})
            elif exact_with:
                unrec_fixed_by_top.append({"pid": t["pid"], "top_mark": t["top_mark"], "hdr": t["hdr"], "match": exact_with[0]})

    g_n34 = [t for t in tablets if t["top_mark"] == "1(N34)"]
    g_2n01 = [t for t in tablets if t["top_mark"] == "2(N01)"]
    g_any = g_n34 + g_2n01
    g_none = [t for t in tablets if t["top_mark"] == "NONE"]

    def summarize(grp):
        n = len(grp)
        m157 = sum(1 for t in grp if t["hdr"] == "M157")
        n39 = sum(1 for t in grp if t["has_n39"])
        n23 = sum(1 for t in grp if t["has_n23"])
        seal = sum(1 for t in grp if t["has_any_seal"])
        susa = sum(1 for t in grp if "Susa" in t["provenience"])
        lines = [t["n_lines"] for t in grp]
        dims = [(t["height"], t["width"], t["thickness"]) for t in grp if t["height"] and t["width"] and t["thickness"]]
        return {
            "n": n, "m157_n": m157, "m157_rate": m157 / n,
            "n39_n": n39, "n39_rate": n39 / n,
            "n23_n": n23, "n23_rate": n23 / n,
            "seal_n": seal, "seal_rate": seal / n,
            "susa_rate": susa / n,
            "median_lines": float(np.median(lines)),
            "mean_lines": float(np.mean(lines)),
            "n_dims": len(dims),
            "median_dims_mm": [float(x) for x in np.median(dims, axis=0)] if dims else None,
            "top_headers": collections.Counter(t["hdr"] for t in grp if t["hdr"]).most_common(6),
        }

    # Fisher exact tests: @top 1(N34) vs NONE
    def ftest(a1, n1, a2, n2):
        odds, p = fisher_exact([[a1, n1 - a1], [a2, n2 - a2]])
        return {"odds_ratio": float(odds), "p_value": float(p)}

    s_n34 = summarize(g_n34)
    s_2n01 = summarize(g_2n01)
    s_none = summarize(g_none)
    u_lines = mannwhitneyu([t["n_lines"] for t in g_n34], [t["n_lines"] for t in g_none], alternative="two-sided")

    return {
        "arithmetic_exclusion_test": {
            "reconciled_tier1_with_top_outside_sum": len(rec_with_top),
            "unreconciled_fixed_by_adding_top": len(unrec_fixed_by_top),
            "reconciled_examples": rec_with_top[:10],
            "fixed_examples": unrec_fixed_by_top[:5],
        },
        "groups": {"1(N34)": s_n34, "2(N01)": s_2n01, "NONE": s_none},
        "tests_1N34_vs_NONE": {
            "M157_header": ftest(s_n34["m157_n"], s_n34["n"], s_none["m157_n"], s_none["n"]),
            "N39_capacity": ftest(s_n34["n39_n"], s_n34["n"], s_none["n39_n"], s_none["n"]),
            "N23_decimal": ftest(s_n34["n23_n"], s_n34["n"], s_none["n23_n"], s_none["n"]),
            "cylinder_seal": ftest(s_n34["seal_n"], s_n34["n"], s_none["seal_n"], s_none["n"]),
            "line_count_mwu_p": float(u_lines.pvalue),
        },
        "tests_1N34_vs_2N01": {
            "M157_header": ftest(s_n34["m157_n"], s_n34["n"], s_2n01["m157_n"], s_2n01["n"]),
            "N39_capacity": ftest(s_n34["n39_n"], s_n34["n"], s_2n01["n39_n"], s_2n01["n"]),
            "N23_decimal": ftest(s_n34["n23_n"], s_n34["n"], s_2n01["n23_n"], s_2n01["n"]),
        },
    }


def jaccard(a: set, b: set):
    if not a and not b:
        return None
    return len(a & b) / len(a | b)


def permutation_cluster_test(items, labels, pair_fn, higher_is_more_similar: bool, rng, n_perm=1000):
    """Within-label vs between-label pairwise similarity/distance with 1,000x label permutation null."""
    n = len(items)
    # Precompute pairwise matrix
    mat = {}
    for i in range(n):
        for j in range(i + 1, n):
            v = pair_fn(items[i], items[j])
            if v is not None:
                mat[(i, j)] = v

    def stat(lbls):
        same, diff = [], []
        for (i, j), v in mat.items():
            if lbls[i] == lbls[j]:
                same.append(v)
            else:
                diff.append(v)
        if not same or not diff:
            return None, None, 0, 0
        return float(np.mean(same)), float(np.mean(diff)), len(same), len(diff)

    obs_s, obs_d, ns, nd = stat(labels)
    if obs_s is None:
        return None
    obs_gap = (obs_s - obs_d) if higher_is_more_similar else (obs_d - obs_s)
    null_same, null_gap = [], []
    lbl_copy = list(labels)
    for _ in range(n_perm):
        rng.shuffle(lbl_copy)
        s, d, _, _ = stat(lbl_copy)
        if s is not None:
            null_same.append(s)
            null_gap.append((s - d) if higher_is_more_similar else (d - s))
    mu_s, sd_s = float(np.mean(null_same)), float(np.std(null_same))
    mu_g, sd_g = float(np.mean(null_gap)), float(np.std(null_gap))
    z_same = (obs_s - mu_s) / sd_s if sd_s > 0 else 0.0
    z_gap = (obs_gap - mu_g) / sd_g if sd_g > 0 else 0.0
    p = (1 + sum(1 for g in null_gap if g >= obs_gap)) / (len(null_gap) + 1)
    return {
        "n_items": n, "n_same_pairs": ns, "n_diff_pairs": nd,
        "same_mean": obs_s, "diff_mean": obs_d,
        "null_same_mean": mu_s, "null_same_sd": sd_s,
        "z_same": z_same, "z_gap": z_gap, "p_value": p,
    }


def build_geom_vectors(subset):
    """Build raw z-scored 4D geometry (log H, log W, log T, H/W) AND OLS line-count-residualized geometry."""
    valid = [t for t in subset if t["height"] and t["width"] and t["thickness"]]
    X_raw = np.array([[math.log(t["height"]), math.log(t["width"]), math.log(t["thickness"]), t["height"] / t["width"]]
                      for t in valid])
    z_raw = (X_raw - X_raw.mean(0)) / np.where(X_raw.std(0) > 0, X_raw.std(0), 1.0)
    # OLS residualize against log(1 + n_lines)
    x_ln = np.array([math.log(1.0 + t["n_lines"]) for t in valid])
    A = np.column_stack([np.ones_like(x_ln), x_ln])
    coef, _, _, _ = np.linalg.lstsq(A, X_raw, rcond=None)
    X_res = X_raw - A @ coef
    z_res = (X_res - X_res.mean(0)) / np.where(X_res.std(0) > 0, X_res.std(0), 1.0)
    # Scale-invariant shape: (H/W, T/sqrt(H*W))
    X_shp = np.array([[t["height"] / t["width"], t["thickness"] / math.sqrt(t["height"] * t["width"])] for t in valid])
    z_shp = (X_shp - X_shp.mean(0)) / np.where(X_shp.std(0) > 0, X_shp.std(0), 1.0)
    return valid, z_raw, z_res, z_shp


def run_exp1c(tablets, rng):
    """
    Exp 1C: Individual Cylinder-Seal Scribal/Official Fingerprinting (All 93 PES-sealed
    tablets AND strictly stratified within institution header == M157 ONLY).
    """
    # Use single-primary-seal assignment (only 1 tablet P008642 carries two seals PES0222+PES0924; keep primary sorted)
    sealed = [t for t in tablets if t["seals"]]
    seal_counts = collections.Counter(t["seals"][0] for t in sealed)
    repeated_seals = {s: c for s, c in seal_counts.items() if c >= 2}

    # 1. Global all-sealed permutation tests (n=93)
    s_hdr = [t for t in sealed if t["hdr"]]
    res_all_hdr = permutation_cluster_test(
        s_hdr, [t["seals"][0] for t in s_hdr],
        lambda a, b: 1.0 if a["hdr"] == b["hdr"] else 0.0, True, rng, 1000
    )
    res_all_body = permutation_cluster_test(
        sealed, [t["seals"][0] for t in sealed],
        lambda a, b: jaccard(a["body_m"], b["body_m"]), True, rng, 1000
    )
    valid_all, z_raw, z_res, z_shp = build_geom_vectors(sealed)
    res_all_geom_raw = permutation_cluster_test(
        list(range(len(valid_all))), [t["seals"][0] for t in valid_all],
        lambda i, j: float(np.linalg.norm(z_raw[i] - z_raw[j])), False, rng, 1000
    )
    res_all_geom_res = permutation_cluster_test(
        list(range(len(valid_all))), [t["seals"][0] for t in valid_all],
        lambda i, j: float(np.linalg.norm(z_res[i] - z_res[j])), False, rng, 1000
    )
    res_all_geom_shp = permutation_cluster_test(
        list(range(len(valid_all))), [t["seals"][0] for t in valid_all],
        lambda i, j: float(np.linalg.norm(z_shp[i] - z_shp[j])), False, rng, 1000
    )

    # 2. Strict within-institution stratification: header == M157 ONLY!
    m157_sealed = [t for t in sealed if t["hdr"] == "M157"]
    res_m157_body = permutation_cluster_test(
        m157_sealed, [t["seals"][0] for t in m157_sealed],
        lambda a, b: jaccard(a["body_m"], b["body_m"]), True, rng, 1000
    )
    valid_m157, mz_raw, mz_res, mz_shp = build_geom_vectors(m157_sealed)
    res_m157_geom_raw = permutation_cluster_test(
        list(range(len(valid_m157))), [t["seals"][0] for t in valid_m157],
        lambda i, j: float(np.linalg.norm(mz_raw[i] - mz_raw[j])), False, rng, 1000
    )
    res_m157_geom_res = permutation_cluster_test(
        list(range(len(valid_m157))), [t["seals"][0] for t in valid_m157],
        lambda i, j: float(np.linalg.norm(mz_res[i] - mz_res[j])), False, rng, 1000
    )
    res_m157_geom_shp = permutation_cluster_test(
        list(range(len(valid_m157))), [t["seals"][0] for t in valid_m157],
        lambda i, j: float(np.linalg.norm(mz_shp[i] - mz_shp[j])), False, rng, 1000
    )

    # 3. Leave-one-out 1-NN seal identification within M157 (PES0329 vs PES0334 vs OTHER_M157_SEALS)
    # Using ONLY body M-sign Jaccard (strictly excluding M157!)
    def loo_3class(sub, lbls):
        correct = 0
        for i in range(len(sub)):
            best_sim, best_l = -1.0, None
            # mean similarity to each class (nearest centroid in Jaccard space)
            for cls in sorted(set(lbls)):
                sims = [jaccard(sub[i]["body_m"], sub[j]["body_m"]) for j in range(len(sub)) if j != i and lbls[j] == cls]
                sims = [s for s in sims if s is not None]
                if sims and np.mean(sims) > best_sim:
                    best_sim = float(np.mean(sims))
                    best_l = cls
            if best_l == lbls[i]:
                correct += 1
        return correct / len(sub)

    m157_3lbl = [t["seals"][0] if t["seals"][0] in ("PES0329", "PES0334") else "OTHER_SEAL" for t in m157_sealed]
    obs_loo = loo_3class(m157_sealed, m157_3lbl)
    null_loo = []
    lc = list(m157_3lbl)
    for _ in range(1000):
        rng.shuffle(lc)
        null_loo.append(loo_3class(m157_sealed, lc))
    p_loo = (1 + sum(1 for x in null_loo if x >= obs_loo)) / (len(null_loo) + 1)

    # Per-seal profiles for repeated seals
    seal_profiles = []
    for s, cnt in sorted(repeated_seals.items(), key=lambda kv: -kv[1]):
        sub = [t for t in sealed if s in t["seals"]]
        hdrs = collections.Counter(t["hdr"] for t in sub if t["hdr"]).most_common(3)
        dims = [(t["height"], t["width"], t["thickness"]) for t in sub if t["height"] and t["width"] and t["thickness"]]
        top_n = sum(1 for t in sub if t["top_mark"] != "NONE")
        bm = collections.Counter(m for t in sub for m in t["body_m"]).most_common(6)
        seal_profiles.append({
            "seal": s, "n": len(sub), "n_dims": len(dims),
            "median_dims_mm": [round(float(x), 1) for x in np.median(dims, axis=0)] if dims else None,
            "aspect_hw_mean": round(float(np.mean([d[0] / d[1] for d in dims])), 2) if dims else None,
            "top_mark_rate": round(top_n / len(sub), 3),
            "headers": hdrs,
            "top_body_M": bm,
            "tablets": [t["pid"] for t in sub],
        })

    return {
        "n_sealed_tablets": len(sealed),
        "n_unique_seals": len(seal_counts),
        "n_repeated_seals": len(repeated_seals),
        "n_tablets_in_repeated_seals": sum(repeated_seals.values()),
        "all_sealed_tests": {
            "header_match": res_all_hdr,
            "body_M_jaccard_excl_hdr": res_all_body,
            "geom_3d_raw": res_all_geom_raw,
            "geom_3d_line_resid": res_all_geom_res,
            "geom_shape_scale_inv": res_all_geom_shp,
        },
        "within_M157_tests": {
            "n_m157_sealed": len(m157_sealed),
            "n_m157_dims": len(valid_m157),
            "seal_breakdown": collections.Counter(t["seals"][0] for t in m157_sealed).most_common(10),
            "body_M_jaccard_excl_M157": res_m157_body,
            "geom_3d_raw": res_m157_geom_raw,
            "geom_3d_line_resid": res_m157_geom_res,
            "geom_shape_scale_inv": res_m157_geom_shp,
            "loo_3class_body_acc": obs_loo,
            "loo_3class_null_mean": float(np.mean(null_loo)),
            "loo_3class_null_sd": float(np.std(null_loo)),
            "loo_3class_p": p_loo,
        },
        "repeated_seal_profiles": seal_profiles,
    }


def make_figure(res1a, res1b, res1c, tablets, outpath):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=160)

    # Panel A: Multi-row & Cross-face Continuation ILP vs 1,000x Mismatch & Wrong Radix
    ax = axes[0]
    t1 = res1a["topology_I_col2_continuation"]
    t2 = res1a["topology_II_multirow_partition"]
    cats = ["Col2 Cont.\n(Exact)", "Col2 Cont.\n(+1 #/? fix)", "Multi-Row\nExact Part.", "Multi-Row\nSum Cons."]
    obs_v = [t1["exact_hits"], t1["exact_hits"] + len(t1["soft_dmg_repairs"]),
             t2["exact_partition_total"], t2["exact_partition_single_sys"] + t2["sum_conservation_only"]]
    null_v = [t1["null_1000x_mean"], t1["null_1000x_mean"],
              t2["null_1000x_part_mean"], t2["null_1000x_sum_mean"]]
    wrong_v = [max(t1["wrong_radix_exact"].values()), max(t1["wrong_radix_exact"].values()),
               max(t2["wrong_radix_partition"].values()), max(t2["wrong_radix_partition"].values())]
    x = np.arange(len(cats))
    w = 0.27
    ax.bar(x - w, obs_v, w, color="#1f6f8b", label="Observed (PE Mixed-Radix)")
    ax.bar(x, null_v, w, color="#d9534f", alpha=0.85, label="1,000x Mismatch Null Mean")
    ax.bar(x + w, wrong_v, w, color="#8c8c8c", alpha=0.85, label="Wrong Radix (Octal/Duodec)")
    for i, v in enumerate(obs_v):
        ax.text(x[i] - w, v + 0.25, f"{v}", ha="center", va="bottom", fontsize=9, fontweight="bold", color="#1f6f8b")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.5)
    ax.set_ylim(0, max(obs_v) + 1.2)
    ax.set_ylabel("Reconciled Tablets (count)")
    ax.set_title("A. Generalized Multi-Row & Cross-Face ILP", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(axis="y", alpha=0.25)

    # Panel B: @top 1(N34) vs 2(N01) vs NONE Epigraphic Profile
    ax = axes[1]
    grps = res1b["groups"]
    metrics = ["M157 Header", "N39 Capacity (C)", "N23 Decimal (D)", "Cylinder Seal"]
    keys = ["m157_rate", "n39_rate", "n23_rate", "seal_rate"]
    xm = np.arange(len(metrics))
    w = 0.26
    ax.bar(xm - w, [100 * grps["1(N34)"][k] for k in keys], w, color="#2a9d8f", label="@top 1(N34) (n=92)")
    ax.bar(xm, [100 * grps["2(N01)"][k] for k in keys], w, color="#e9c46a", label="@top 2(N01) (n=19)")
    ax.bar(xm + w, [100 * grps["NONE"][k] for k in keys], w, color="#6c757d", alpha=0.75, label="No @top (n=1,481)")
    ax.set_xticks(xm)
    ax.set_xticklabels(metrics, fontsize=8.5, rotation=12)
    ax.set_ylabel("Prevalence (%)")
    ax.set_title("B. @top Edge-Mark Functional Profile", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.5, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Individual Cylinder-Seal Fingerprinting (Global & Strictly Within M157)
    ax = axes[2]
    # Plot Z-scores (positive = stronger same-seal clustering) across all 8 tests
    a_t = res1c["all_sealed_tests"]
    m_t = res1c["within_M157_tests"]
    labels = [
        "All: Header Match",
        "All: Body M Jaccard",
        "All: 3D Geom (raw)",
        "All: 3D Geom (resid)",
        "M157-only: Body M",
        "M157-only: 3D (raw)",
        "M157-only: 3D (resid)",
    ]
    zvals = [
        a_t["header_match"]["z_gap"],
        a_t["body_M_jaccard_excl_hdr"]["z_gap"],
        a_t["geom_3d_raw"]["z_gap"],
        a_t["geom_3d_line_resid"]["z_gap"],
        m_t["body_M_jaccard_excl_M157"]["z_gap"],
        m_t["geom_3d_raw"]["z_gap"],
        m_t["geom_3d_line_resid"]["z_gap"],
    ]
    pvals = [
        a_t["header_match"]["p_value"],
        a_t["body_M_jaccard_excl_hdr"]["p_value"],
        a_t["geom_3d_raw"]["p_value"],
        a_t["geom_3d_line_resid"]["p_value"],
        m_t["body_M_jaccard_excl_M157"]["p_value"],
        m_t["geom_3d_raw"]["p_value"],
        m_t["geom_3d_line_resid"]["p_value"],
    ]
    colors = ["#264653"] * 4 + ["#e76f51"] * 3
    y = np.arange(len(labels))
    ax.barh(y, zvals, color=colors, alpha=0.9)
    ax.axvline(1.96, color="#444444", linestyle="--", linewidth=1.0, label="Z = +1.96 (p≈0.025)")
    for i, (zv, pv) in enumerate(zip(zvals, pvals)):
        ax.text(zv + 0.15, i, f"+{zv:.2f}σ (p={pv:.3f})", va="center", fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(0, max(zvals) * 1.48)
    ax.set_xlabel("Same-Seal Clustering Z-score (1,000x Perm.)")
    ax.set_title("C. Individual Cylinder-Seal Fingerprints", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.5, loc="lower right")
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    plt.savefig(outpath, dpi=160)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--outdir", default=".local-data/out_p1")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    meta = ensure_data(args.datadir, args.download)
    tablets = parse_tablets(
        os.path.join(args.datadir, "proto_elamite.atf"),
        os.path.join(args.datadir, "proto_elamite_catalog.csv"),
    )
    rng = random.Random(20261231)
    res1a = run_exp1a(tablets, rng)
    res1b = run_exp1b(tablets)
    res1c = run_exp1c(tablets, rng)

    out = {
        "data_sha256": meta,
        "n_tablets": len(tablets),
        "exp1a_generalized_ilp": res1a,
        "exp1b_top_edge_marks": res1b,
        "exp1c_cylinder_seal_fingerprints": res1c,
    }
    json_path = os.path.join(args.outdir, "pe_ilp_edge_seal_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)

    # Save concise CSV table of solved multi-row/continuation tablets & repeated cylinder seals
    csv_path = os.path.join(args.outdir, "pe_seal_and_ilp_summary.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["section", "id", "metric_or_sys", "value_1", "value_2", "detail"])
        for x in res1a["topology_I_col2_continuation"]["exact_list"]:
            w.writerow(["col2_cont_exact", x["pid"], "/".join(x["systems"]), x["obv_sum"], x["col1_sum"], f"col2={x['col2_sum']}"])
        for x in res1a["topology_I_col2_continuation"]["soft_dmg_repairs"]:
            w.writerow(["col2_cont_soft_dmg", x["pid"], x["sys"], x["total"], "", x["fix"]])
        for x in res1a["topology_I_col2_continuation"]["multi_commodity_gap_audits"]:
            w.writerow(["col2_commodity_audit", x["pid"], f"{x['n_matched_commodities']}/{x['n_c2_rows']}", "", "", json.dumps(x["commodities"])])
        for x in res1a["topology_II_multirow_partition"]["exact_partition_list"]:
            w.writerow(["multirow_exact_part", x["pid"], x["sys"], x["n_obv"], x["n_rev"], f"totals={x['rev_totals']};dmg={x['has_dmg']};comm_b={x['comm_aligned_buckets']};reg={x['has_grooved_register_split']}"])
        for sp in res1c["repeated_seal_profiles"]:
            w.writerow(["repeated_seal", sp["seal"], f"n={sp['n']}", sp["median_dims_mm"], sp["top_mark_rate"], f"hdrs={sp['headers']}"])

    fig_path = os.path.join(args.outdir, "fig1_pe_ilp_edge_seal_fingerprints.png")
    make_figure(res1a, res1b, res1c, tablets, fig_path)

    # Print concise stdout summary
    print("=== EXP 1A: GENERALIZED MULTI-ROW & CONTINUATION ILP ===")
    t1 = res1a["topology_I_col2_continuation"]
    print(f"  Topology I (obv+col1=col2): exact={t1['exact_hits']}/{t1['complete_col2_tablets']} (null={t1['null_1000x_mean']:.3f}, max={t1['null_1000x_max']}, p={t1['p_value']:.4f}), wrong={t1['wrong_radix_exact']}")
    print(f"    soft #/? fixes={len(t1['soft_dmg_repairs'])} {t1['soft_dmg_repairs']} | clean fixes={len(t1['soft_clean_repairs'])}")
    print(f"    multi-commodity gap audits: {len(t1['multi_commodity_gap_audits'])} -> {[(x['pid'], x['n_matched_commodities']) for x in t1['multi_commodity_gap_audits']]}")
    t2 = res1a["topology_II_multirow_partition"]
    print(f"  Topology II (multi-row rev partition, n={t2['total_multirow_no_gap_tablets']}): exact_part={t2['exact_partition_total']} (single={t2['exact_partition_single_sys']}, mixed={t2['exact_partition_mixed_sys']}; null={t2['null_1000x_part_mean']:.3f}, max={t2['null_1000x_part_max']}, p={t2['p_value_part']:.4f}), sum_only={t2['sum_conservation_only']}, wrong={t2['wrong_radix_partition']}")
    for x in t2["exact_partition_list"]:
        print(f"    PART: {x['pid']} ({x['desig']}) sys={x['sys']} obv={x['n_obv']} rev={x['n_rev']} totals={x['rev_totals']} dmg={x['has_dmg']} comm_b={x['comm_aligned_buckets']} groove={x['has_grooved_register_split']}")

    print("\n=== EXP 1B: @top EDGE MARKS ===")
    ae = res1b["arithmetic_exclusion_test"]
    print(f"  Reconciled Tier-1 with @top OUTSIDE sum: {ae['reconciled_tier1_with_top_outside_sum']} | Unreconciled fixed by @top: {ae['unreconciled_fixed_by_adding_top']}")
    for k, v in res1b["tests_1N34_vs_NONE"].items():
        print(f"  1(N34) vs NONE [{k}]: {v}")

    print("\n=== EXP 1C: CYLINDER-SEAL INDIVIDUAL FINGERPRINTING ===")
    print("  All 93 sealed:")
    for k, v in res1c["all_sealed_tests"].items():
        print(f"    {k:24s}: same={v['same_mean']:.4f} vs diff={v['diff_mean']:.4f} | Z_gap={v['z_gap']:+.2f}σ (p={v['p_value']:.4f})")
    print(f"  Strictly within M157 (n={res1c['within_M157_tests']['n_m157_sealed']}, dims={res1c['within_M157_tests']['n_m157_dims']}):")
    for k in ["body_M_jaccard_excl_M157", "geom_3d_raw", "geom_3d_line_resid", "geom_shape_scale_inv"]:
        v = res1c["within_M157_tests"][k]
        print(f"    {k:24s}: same={v['same_mean']:.4f} vs diff={v['diff_mean']:.4f} | Z_gap={v['z_gap']:+.2f}σ (p={v['p_value']:.4f})")
    print(f"    LOO 3-class body-M acc: {res1c['within_M157_tests']['loo_3class_body_acc']:.3f} vs null {res1c['within_M157_tests']['loo_3class_null_mean']:.3f}±{res1c['within_M157_tests']['loo_3class_null_sd']:.3f} (p={res1c['within_M157_tests']['loo_3class_p']:.4f})")


if __name__ == "__main__":
    main()
