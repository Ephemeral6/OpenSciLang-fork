#!/usr/bin/env python3
"""
Proto-Elamite Round-2 Deep Accounting Solver (CDLI Public Corpus)
=================================================================
Extends 20261231-033534-kdz88ht7ww-coder-4fac by testing three open problems:
  1. Grooved/variant numerals (@b, @c, N02): 1:1 isomorphism vs alternative
     scale hypotheses (1:2, 2:1, 1:3, 3:2, 5:6) with 1,000x mismatch controls.
  2. Multi-column reverse continuations (@reverse @column 2 totals) and
     commodity-partitioned multi-total reconciliation across Tier 2 (N=140)
     and held-out splits, with synchronized 1,000x mismatch controls.
  3. Embedded-unit ration sign audit (|Mxxx+1(Nyy)|) testing both positive
     matches and explicit counterexamples (e.g., |M036+1(N14)|, P008825).

Data source:
  CDLI Proto-Elamite ATF transliterations (Public Domain, credit: CDLI Contributors):
  https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000

Usage:
  python proto_elamite_r2_deep.py --input proto_elamite.atf --outdir .
  python proto_elamite_r2_deep.py --download --outdir .
"""

import argparse
import collections
import csv
import hashlib
import json
import os
import random
import re
from fractions import Fraction

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


CDLI_ATF_URL = (
    "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+"
    "%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000"
)

SYSTEMS_BASE = {
    "D": {
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2), "N01": Fraction(1),
        "N14": Fraction(10), "N23": Fraction(100), "N51": Fraction(1000),
        "N51G": Fraction(1000), "N54G": Fraction(5000), "N54": Fraction(10000),
    },
    "S": {
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2), "N01": Fraction(1),
        "N14": Fraction(10), "N34": Fraction(60), "N48": Fraction(600),
        "N45": Fraction(3600), "N50": Fraction(36000),
    },
    "B": {
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2), "N01": Fraction(1),
        "N14": Fraction(10), "N34": Fraction(60), "N51": Fraction(120),
        "N54": Fraction(1200), "N54G": Fraction(7200),
    },
    "C": {
        "N39C": Fraction(1, 120), "N30D": Fraction(1, 60), "N30C": Fraction(1, 30),
        "N24": Fraction(1, 10), "N39B": Fraction(1, 5), "N01": Fraction(1),
        "N14": Fraction(6), "N45": Fraction(60), "N34": Fraction(180),
        "N48": Fraction(1800), "N46": Fraction(10800),
    },
    "A": {
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2), "N01": Fraction(1),
        "N14": Fraction(18), "N45": Fraction(180), "N34": Fraction(1080),
        "N48": Fraction(10800),
    },
}


def norm_sign(sign: str) -> str:
    return sign.replace("N1@b", "N01@b").replace("N1B", "N01@b").replace("N14B", "N14@b")


def extend_scale(vm: dict, alpha_b=Fraction(1), alpha_c=Fraction(1), n02=Fraction(1)) -> dict:
    ext = dict(vm)
    for k, v in list(vm.items()):
        ext[k + "@b"] = v * alpha_b
        ext[k + "@c"] = v * alpha_c
    ext["N02"] = n02
    return ext


def parse_surface_lines(txt: str):
    brk_dollar = bool(re.search(r"^\$.*(broken|missing|destroyed|effaced)", txt, re.M | re.I))
    lines = []
    brk_num = False
    has_hash = False
    for line in txt.splitlines():
        ls = line.strip()
        m = re.match(r"^(\d+[a-zA-Z]?)['\"]*\.\s*(.*)$", ls)
        if not m:
            continue
        rest = m.group(2)
        left, right = rest.rsplit(",", 1) if "," in rest else ("", rest)
        if "," in rest or "(N" in right:
            if re.search(r"(?<![A-Za-z0-9])n(?![A-Za-z0-9])|\[\.\.\.\]|\[[^\]]*\d+\(N|\bx\b", right):
                brk_num = True
            if re.search(r"\d+\(N[A-Za-z0-9~@_]+\)[#?]", right):
                has_hash = True
        toks = [(int(c), norm_sign(s)) for c, s in re.findall(r"(\d+)\((N[A-Za-z0-9~@_]+)\)", right)]
        if toks:
            msigns = re.findall(r"(?:\|[A-Z0-9~_+()]+\||M\d+(?:~[a-z0-9]+)?)", left)
            comm = msigns[-1] if msigns else ""
            emb_m = re.search(r"\+1\((N[A-Za-z0-9@]+)\)", comm)
            emb_unit = norm_sign(emb_m.group(1)) if emb_m else ""
            lines.append({
                "lno": m.group(1),
                "comm": comm,
                "base_comm": comm.split("~")[0] if comm else "",
                "emb_unit": emb_unit,
                "left": left.strip(),
                "toks": toks,
            })
    return lines, brk_dollar, brk_num, has_hash


def sum_toks(lines) -> dict:
    c = collections.Counter()
    for x in lines:
        for cnt, s in x["toks"]:
            c[s] += cnt
    return dict(c)


def eval_pair_any(ov: dict, rv: dict, sys_map: dict):
    if not ov or not rv:
        return [], False
    matched = []
    for sn, vm in sys_map.items():
        if all(s in vm for s in ov) and all(s in vm for s in rv):
            so = sum(c * vm[s] for s, c in ov.items())
            sr = sum(c * vm[s] for s, c in rv.items())
            if so == sr and so > 0:
                matched.append(sn)
    return matched, (bool(matched) and ov != rv)


def eval_commodity_partition(entries: list, totals: list, sys_map: dict):
    """
    Deterministic multi-commodity reconciliation:
    Requires >=2 total lines, each with a non-empty base_comm that matches >=1
    entry line, and EVERY total line must balance against its own commodity's
    entry sum (allowing different metrological systems per commodity, as in P008844).
    """
    if len(totals) < 2:
        return False, False, []
    per_line = []
    any_nt = False
    for tx in totals:
        rc = tx["base_comm"]
        if not rc:
            return False, False, []
        sub_entries = [ex for ex in entries if ex["base_comm"] == rc]
        if not sub_entries:
            return False, False, []
        ov_c = sum_toks(sub_entries)
        rv_c = sum_toks([tx])
        ms, nt = eval_pair_any(ov_c, rv_c, sys_map)
        if not ms:
            return False, False, []
        any_nt |= nt
        per_line.append({"comm": rc, "n_entries": len(sub_entries), "systems": ms, "nontriv": nt})
    return True, any_nt, per_line


def eval_unified_tablet(rec: dict, sys_ext: dict, use_grooved=True, use_multicol=True, use_commpart=True):
    """
    Returns (balanced, nontriv, rule_tag, matched_systems)
    """
    smap = sys_ext if use_grooved else SYSTEMS_BASE
    # 1. Direct obv == rev
    ms, nt = eval_pair_any(rec["ov"], rec["rv"], smap)
    if ms:
        has_gr = any("@b" in s or "@c" in s or s == "N02" for s in set(rec["ov"]) | set(rec["rv"]))
        tag = "grooved_1to1" if has_gr else "base_direct"
        return True, nt, tag, ms

    # 2. Multi-column reverse continuation (obv + rev_col1..k-1 == rev_col_k)
    if use_multicol and rec["mc_entries"] is not None:
        ms_mc, nt_mc = eval_pair_any(rec["mc_ov"], rec["mc_rv"], smap)
        if ms_mc:
            return True, nt_mc, "multicol_rev_direct", ms_mc
        if use_commpart:
            ok_cp, nt_cp, _ = eval_commodity_partition(rec["mc_entries"], rec["mc_totals"], smap)
            if ok_cp:
                return True, nt_cp, "multicol_rev_commpart", ["MULTI"]

    # 3. Standard obv -> multi-row rev commodity-partitioned reconciliation
    if use_commpart:
        ok_cp, nt_cp, _ = eval_commodity_partition(rec["ol"], rec["rl"], smap)
        if ok_cp:
            return True, nt_cp, "comm_partitioned", ["MULTI"]

    return False, False, "", []


def run_unified_eval(sub: list, sys_ext: dict, use_grooved=True, use_multicol=True, use_commpart=True, n_perm=1000, seed=42):
    n = len(sub)
    eq = nt = 0
    tags = collections.Counter()
    hit_pids = []
    for r in sub:
        b, nt_f, tag, _ = eval_unified_tablet(r, sys_ext, use_grooved, use_multicol, use_commpart)
        if b:
            eq += 1
            tags[tag] += 1
            hit_pids.append((r["pid"], tag, nt_f))
            if nt_f:
                nt += 1
    rng = random.Random(seed)
    null_eq, null_nt = [], []
    for _ in range(n_perm):
        sh = list(range(n))
        rng.shuffle(sh)
        pe = pnt = 0
        for i, j in enumerate(sh):
            if i == j:
                continue
            # Build mismatched hybrid tablet: obverse/entries from i, reverse/totals from j
            hyb = {
                "ov": sub[i]["ov"], "ol": sub[i]["ol"],
                "rv": sub[j]["rv"], "rl": sub[j]["rl"],
                "mc_entries": sub[i]["mc_entries"] if sub[j]["mc_totals"] is not None else None,
                "mc_totals": sub[j]["mc_totals"],
                "mc_ov": sub[i]["mc_ov"] if sub[i]["mc_ov"] is not None else sub[i]["ov"],
                "mc_rv": sub[j]["mc_rv"],
            }
            b, nt_f, _, _ = eval_unified_tablet(hyb, sys_ext, use_grooved, use_multicol, use_commpart)
            if b:
                pe += 1
                if nt_f:
                    pnt += 1
        null_eq.append(pe)
        null_nt.append(pnt)
    return {
        "n": n,
        "exact": eq,
        "exact_rate": round(eq / max(1, n), 4),
        "nontriv": nt,
        "nontriv_rate": round(nt / max(1, n), 4),
        "rule_breakdown": dict(tags),
        "null_eq_mean": round(float(np.mean(null_eq)), 4),
        "null_eq_max": int(max(null_eq)),
        "p_eq": round((sum(1 for x in null_eq if x >= eq) + 1) / (n_perm + 1), 4),
        "null_nt_mean": round(float(np.mean(null_nt)), 4),
        "null_nt_max": int(max(null_nt)),
        "p_nt": round((sum(1 for x in null_nt if x >= nt) + 1) / (n_perm + 1), 4),
        "lift_over_null": round(eq / max(1e-9, float(np.mean(null_eq))), 1),
        "hit_pids": hit_pids,
    }


def make_figure(res: dict, outdir: str):
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10, "figure.dpi": 150})
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.8))

    # Panel A: Grooved (@b/@c/N02) scale hypothesis test (N=17)
    ax = axes[0]
    hyps = res["grooved_scale_test"]
    lbls = [h["short_label"] for h in hyps]
    nt_vals = [h["nontriv"] for h in hyps]
    tr_vals = [h["exact"] - h["nontriv"] for h in hyps]
    null_vals = [h["null_nt_mean"] for h in hyps]
    x = np.arange(len(lbls))
    w = 0.38
    ax.bar(x - w/2, nt_vals, w, color="#1f5a96", label="Non-trivial carry / mixed balance")
    ax.bar(x - w/2, tr_vals, w, bottom=nt_vals, color="#9ecae1", label="Trivial identical-sign match")
    ax.bar(x + w/2, null_vals, w, color="#d95f5f", label="Random mismatch null (1k perms)")
    for i, h in enumerate(hyps):
        p_txt = f"p={h['p_nt']:.3f}" if h["nontriv"] > 0 else "0 nt"
        ax.text(i - w/2, h["exact"] + 0.15, f"{h['exact']} ({p_txt})", ha="center", va="bottom",
                fontsize=8, fontweight="bold" if i == 0 else "normal", color="#1f5a96" if i == 0 else "#444444")
    ax.set_xticks(x)
    ax.set_xticklabels(lbls, fontsize=8.5)
    ax.set_ylabel("Balanced Tablets (Grooved Tier 2, N = 17)")
    ax.set_ylim(0, 6.4)
    ax.set_title("A. Grooved/Variant Numerals (@b/@c/N02): 1:1 Isomorphism Test")
    ax.legend(loc="upper right", fontsize=8, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Incremental accounting lift (R1 Base vs R2 Extended) vs Null
    ax = axes[1]
    stages = [
        ("Tier 2\n(N=140)\nR1 Base", res["progression"]["tier2_r1_base"]),
        ("Tier 2\n(N=140)\n+Grooved 1:1", res["progression"]["tier2_plus_grooved"]),
        ("Tier 2\n(N=140)\n+MultiCol/Part", res["progression"]["tier2_full_r2"]),
        ("Tier 1 Held-Out\n(N=52)\nR1 Base", res["progression"]["tier1_held_r1_base"]),
        ("Tier 1 Held-Out\n(N=52)\nR2 Extended", res["progression"]["tier1_held_r2"]),
        ("Tier 0 Undmg\n(N=47)\nR2 Extended", res["progression"]["tier0_r2"]),
    ]
    xs = np.arange(len(stages))
    real_pct = [100 * d["exact"] / d["n"] for _, d in stages]
    nt_pct = [100 * d["nontriv"] / d["n"] for _, d in stages]
    null_pct = [100 * d["null_eq_mean"] / d["n"] for _, d in stages]
    w2 = 0.36
    ax.bar(xs - w2/2, nt_pct, w2, color="#2b8a57", label="Non-trivial exact balance")
    ax.bar(xs - w2/2, [r - nt for r, nt in zip(real_pct, nt_pct)], w2, bottom=nt_pct,
           color="#a1d99b", label="Trivial no-carry balance")
    ax.bar(xs + w2/2, null_pct, w2, color="#d95f5f", label="Synchronized mismatch null (1k)")
    for i, (r, (_, d)) in enumerate(zip(real_pct, stages)):
        ax.text(i - w2/2, r + 1.0, f"{r:.1f}%\n({d['exact']}/{d['n']})", ha="center", va="bottom",
                fontsize=7.5, fontweight="bold")
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for lbl, _ in stages], fontsize=7.8)
    ax.set_ylabel("Exact Balance Rate (%)")
    ax.set_ylim(0, 62)
    ax.set_title("B. Proto-Elamite R1 -> R2 Unified Solver Lift vs Mismatch Null")
    ax.legend(loc="upper left", fontsize=8, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig1_proto_elamite_r2_grooved_and_multicol.png"), dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="Proto-Elamite R2 deep accounting solver")
    ap.add_argument("--input", default="", help="Path to CDLI proto_elamite.atf")
    ap.add_argument("--download", action="store_true", help="Download ATF from CDLI (timeout=30)")
    ap.add_argument("--outdir", default=".", help="Output directory")
    ap.add_argument("--perms", type=int, default=1000, help="Monte Carlo permutations")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    if args.download:
        import requests
        r = requests.get(CDLI_ATF_URL, timeout=30, headers={"User-Agent": "OpenSciLang-Research/1.0"})
        r.raise_for_status()
        raw_bytes = r.content
    else:
        with open(args.input, "rb") as f:
            raw_bytes = f.read()
    raw = raw_bytes.decode("utf-8")
    sha256 = hashlib.sha256(raw_bytes).hexdigest()
    blocks = [b for b in re.split(r"(?=^&P\d+)", raw, flags=re.M) if b.strip().startswith("&P")]

    tablets = []
    for b in blocks:
        m = re.match(r"^&(P\d+)\s*=\s*(.*)$", b.splitlines()[0].strip())
        if not m:
            continue
        pid, desig = m.group(1), m.group(2).strip()
        parts = re.split(r"^@(obverse|reverse|top|bottom|left|right|edge|surface[^\n]*)\s*$", b, flags=re.M)
        surfs = {parts[i].strip(): parts[i + 1] for i in range(1, len(parts) - 1, 2)}
        if "obverse" not in surfs or "reverse" not in surfs:
            continue
        ol, obd, obn, oh = parse_surface_lines(surfs["obverse"])
        rl, rbd, rbn, rh = parse_surface_lines(surfs["reverse"])
        if obd or rbd or obn or rbn or len(ol) < 2 or len(rl) < 1:
            continue

        # Multi-column reverse check
        mc_entries = mc_totals = mc_ov = mc_rv = None
        cols = re.split(r"^@column\s+(\d+)\s*$", surfs["reverse"], flags=re.M)
        if len(cols) >= 5:
            col_lines = []
            for i in range(1, len(cols) - 1, 2):
                cl, _, _, _ = parse_surface_lines(cols[i + 1])
                col_lines.append((int(cols[i]), cl))
            if len(col_lines) >= 2 and col_lines[-1][1]:
                mc_entries = ol + [x for _, cl in col_lines[:-1] for x in cl]
                mc_totals = col_lines[-1][1]
                mc_ov = sum_toks(mc_entries)
                mc_rv = sum_toks(mc_totals)

        ov = sum_toks(ol)
        rv = sum_toks(rl)
        split = int(hashlib.sha256(pid.encode()).hexdigest()[:8], 16) % 2
        tablets.append({
            "pid": pid, "desig": desig, "split": split,
            "n_obv": len(ol), "n_rev": len(rl), "has_hash": oh or rh,
            "ol": ol, "rl": rl, "ov": ov, "rv": rv,
            "mc_entries": mc_entries, "mc_totals": mc_totals, "mc_ov": mc_ov, "mc_rv": mc_rv,
        })

    tier2 = tablets
    tier1 = [t for t in tablets if t["n_rev"] == 1]
    tier1_held = [t for t in tier1 if t["split"] == 1]
    tier0 = [t for t in tier1 if not t["has_hash"]]
    grooved_t2 = [t for t in tier2 if any("@b" in s or "@c" in s or s == "N02" for s in set(t["ov"]) | set(t["rv"]))]

    # 1. Grooved (@b/@c/N02) scale hypothesis test
    scale_specs = [
        ("1:1\n(alpha=1)", "1:1 isomorphism (alpha=1)", Fraction(1), Fraction(1), Fraction(1)),
        ("1:2\n(half)", "1:2 half-unit (alpha=1/2)", Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)),
        ("2:1\n(double)", "2:1 double-unit (alpha=2)", Fraction(2), Fraction(2), Fraction(2)),
        ("1:3\n(third)", "1:3 third-unit (alpha=1/3)", Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)),
        ("3:2\n(1.5x)", "3:2 ratio (alpha=3/2)", Fraction(3, 2), Fraction(3, 2), Fraction(3, 2)),
        ("5:6\n(0.83x)", "5:6 ratio (alpha=5/6)", Fraction(5, 6), Fraction(5, 6), Fraction(5, 6)),
    ]
    grooved_res = []
    rng = random.Random(42)
    for short_l, long_l, ab, ac, n2 in scale_specs:
        smap = {sn: extend_scale(vm, ab, ac, n2) for sn, vm in SYSTEMS_BASE.items()}
        eq = nt = 0
        hits = []
        for t in grooved_t2:
            ms, nt_f = eval_pair_any(t["ov"], t["rv"], smap)
            if ms:
                eq += 1
                if nt_f:
                    nt += 1
                hits.append({"pid": t["pid"], "desig": t["desig"], "systems": ms, "nontriv": nt_f, "has_hash": t["has_hash"]})
        null_nt = []
        for _ in range(args.perms):
            sh = list(range(len(grooved_t2)))
            rng.shuffle(sh)
            pnt = 0
            for i, j in enumerate(sh):
                if i == j:
                    continue
                _, nt_f = eval_pair_any(grooved_t2[i]["ov"], grooved_t2[j]["rv"], smap)
                if nt_f:
                    pnt += 1
            null_nt.append(pnt)
        grooved_res.append({
            "short_label": short_l, "hypothesis": long_l, "n": len(grooved_t2),
            "exact": eq, "nontriv": nt,
            "null_nt_mean": round(float(np.mean(null_nt)), 4),
            "null_nt_max": int(max(null_nt)),
            "p_nt": round((sum(1 for x in null_nt if x >= nt) + 1) / (args.perms + 1), 4),
            "hits": hits,
        })

    # 2. Unified R1 -> R2 progression with synchronized mismatch nulls
    sys_1to1 = {sn: extend_scale(vm) for sn, vm in SYSTEMS_BASE.items()}
    prog = {
        "tier2_r1_base": run_unified_eval(tier2, sys_1to1, False, False, False, args.perms, 101),
        "tier2_plus_grooved": run_unified_eval(tier2, sys_1to1, True, False, False, args.perms, 102),
        "tier2_full_r2": run_unified_eval(tier2, sys_1to1, True, True, True, args.perms, 103),
        "tier1_held_r1_base": run_unified_eval(tier1_held, sys_1to1, False, False, False, args.perms, 104),
        "tier1_held_r2": run_unified_eval(tier1_held, sys_1to1, True, True, True, args.perms, 105),
        "tier0_r1_base": run_unified_eval(tier0, sys_1to1, False, False, False, args.perms, 106),
        "tier0_r2": run_unified_eval(tier0, sys_1to1, True, True, True, args.perms, 107),
    }

    # Extract newly recovered tablets in Tier 2 beyond R1 Base
    r1_pids = {p for p, _, _ in prog["tier2_r1_base"]["hit_pids"]}
    newly_recovered = []
    for t in tier2:
        if t["pid"] in r1_pids:
            continue
        b, nt_f, tag, ms = eval_unified_tablet(t, sys_1to1, True, True, True)
        if b:
            newly_recovered.append({
                "pid": t["pid"], "desig": t["desig"], "n_obv": t["n_obv"], "n_rev": t["n_rev"],
                "has_hash": t["has_hash"], "rule": tag, "systems": ms, "nontriv": nt_f,
                "in_tier1_heldout": (t["n_rev"] == 1 and t["split"] == 1),
            })

    # 3. Embedded-unit ration sign audit (|Mxxx+1(Nyy)|)
    vmC = extend_scale(SYSTEMS_BASE["C"])
    vmD = extend_scale(SYSTEMS_BASE["D"])
    emb_audit = []
    for b in blocks:
        m = re.match(r"^&(P\d+)\s*=\s*(.*)$", b.splitlines()[0].strip())
        if not m:
            continue
        pid, desig = m.group(1), m.group(2).strip()
        parts = re.split(r"^@(obverse|reverse|top|bottom|left|right|edge|surface[^\n]*)\s*$", b, flags=re.M)
        surfs = {parts[i].strip(): parts[i + 1] for i in range(1, len(parts) - 1, 2)}
        if "obverse" not in surfs or "reverse" not in surfs:
            continue
        ol, obd, obn, oh = parse_surface_lines(surfs["obverse"])
        rl, rbd, rbn, rh = parse_surface_lines(surfs["reverse"])
        if obd or rbd or obn or rbn or not ol or not rl:
            continue
        if not (any(x["emb_unit"] in vmC for x in ol) and any(
            any(s in {"N39B", "N24", "N30C", "N30D", "N39C", "N39B@b", "N24@b", "N30C@b", "N30D@b"} for _, s in rx["toks"])
            for rx in rl
        )):
            continue
        rev_tot = sum(c * vmC[s] for rx in rl for c, s in rx["toks"] if s in vmC)
        dir_cap = Fraction(0)
        emb_cap = Fraction(0)
        emb_units_used = []
        other_w = []
        for x in ol:
            ss = {s for _, s in x["toks"]}
            if ss & {"N39B", "N24", "N30C", "N30D", "N39C", "N39B@b", "N24@b", "N30C@b", "N30D@b"}:
                if all(s in vmC for s in ss):
                    dir_cap += sum(c * vmC[s] for c, s in x["toks"])
            elif x["emb_unit"] in vmC and all(s in vmD for s in ss):
                cnt = sum(c * vmD[s] for c, s in x["toks"])
                emb_cap += cnt * vmC[x["emb_unit"]]
                emb_units_used.append(f"{x['comm']}x{int(cnt)}")
            elif all(s in vmD for s in ss):
                cnt = sum(c * vmD[s] for c, s in x["toks"])
                other_w.append((x["base_comm"], int(cnt)))
        rem = rev_tot - dir_cap - emb_cap
        tot_ow = sum(c for _, c in other_w)
        if rem < 0:
            status = "COUNTEREXAMPLE_OVERFLOW"
        elif rem == 0 and tot_ow == 0:
            status = "EXACT_ZERO_RESIDUAL"
        elif tot_ow > 0 and rem / tot_ow in (Fraction(1, 120), Fraction(1, 60), Fraction(1, 30), Fraction(1, 15), Fraction(1, 10)):
            status = f"EXACT_WITH_STD_OTHER_RATE({rem/tot_ow})"
        else:
            status = "NON_STD_RESIDUAL"
        emb_audit.append({
            "pid": pid, "desig": desig, "has_hash": oh or rh,
            "rev_cap": str(rev_tot), "direct_cap": str(dir_cap), "embedded_cap": str(emb_cap),
            "residual": str(rem), "embedded_terms": emb_units_used,
            "other_workers": other_w, "status": status,
        })

    # Clean verbose hit_pids from progression before JSON export (keep counts & newly_recovered)
    prog_clean = {k: {kk: vv for kk, vv in v.items() if kk != "hit_pids"} for k, v in prog.items()}
    results = {
        "source_url": CDLI_ATF_URL,
        "source_license": "Public Domain (CDLI Contributors)",
        "source_sha256": sha256,
        "grooved_scale_test": grooved_res,
        "progression": prog_clean,
        "newly_recovered_tier2": newly_recovered,
        "embedded_ration_audit": {
            "n_tablets": len(emb_audit),
            "status_counts": dict(collections.Counter(x["status"] for x in emb_audit)),
            "tablets": emb_audit,
        },
    }

    json_path = os.path.join(args.outdir, "proto_elamite_r2_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    make_figure(results, args.outdir)
    print(f"Wrote {json_path} and fig1_proto_elamite_r2_grooved_and_multicol.png")
    print(json.dumps({
        "grooved_1to1": {k: grooved_res[0][k] for k in ["exact", "nontriv", "null_nt_mean", "p_nt"]},
        "grooved_half": {k: grooved_res[1][k] for k in ["exact", "nontriv", "null_nt_mean", "p_nt"]},
        "tier2_r1_vs_r2": [prog_clean["tier2_r1_base"]["exact"], prog_clean["tier2_full_r2"]["exact"],
                           prog_clean["tier2_full_r2"]["null_eq_mean"], prog_clean["tier2_full_r2"]["p_eq"]],
        "tier1_held_r1_vs_r2": [prog_clean["tier1_held_r1_base"]["exact"], prog_clean["tier1_held_r2"]["exact"],
                                prog_clean["tier1_held_r2"]["null_eq_mean"]],
        "tier0_r1_vs_r2": [prog_clean["tier0_r1_base"]["exact"], prog_clean["tier0_r2"]["exact"]],
        "newly_recovered_count": len(newly_recovered),
        "newly_recovered": [(x["pid"], x["rule"], x["nontriv"]) for x in newly_recovered],
        "embedded_status": results["embedded_ration_audit"]["status_counts"],
    }, indent=2))


if __name__ == "__main__":
    main()
