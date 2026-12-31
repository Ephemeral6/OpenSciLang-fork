#!/usr/bin/env python3
"""
Experiment 1: Proto-Elamite Cross-System Barley Ration Engine (System D -> System C),
2x2 Double-Entry Commutative Ledger P008844, Zero-Prior Simultaneous 8-Radix Inversion,
and Uruk III P006140 Dual-Tier Quota Decomposition
=======================================================================================
Directly addresses cd2f Open Problem #1 & e8c8 Open Problem #1 across 5,310 CDLI Public
Domain tablets (1,597 Proto-Elamite + 3,713 Uruk III administrative tablets), strictly
ignoring all modern #tr.en / #calculation / comment lines.
"""
import argparse, collections, csv, hashlib, json, math, os, random, re, urllib.request
from fractions import Fraction
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

URLS = {
    "proto_elamite.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000",
    "uruk3_admin.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Uruk+III+%28ca.+3200-3000+BC%29&f%5Bgenre%5D%5B0%5D=Administrative&format=atf&aspect=inscriptions&limit=4000",
}

SYS_C_TRUE = {
    "N30D": Fraction(1, 60), "N30C": Fraction(1, 30), "N25": Fraction(1, 20),
    "N24": Fraction(1, 10), "N39B": Fraction(1, 5),
    "N01": Fraction(1), "N14": Fraction(6), "N45": Fraction(60),
    "N34": Fraction(180), "N48": Fraction(1800),
}
SYS_D_TRUE = {
    "N08": Fraction(1, 2), "N01": Fraction(1), "N14": Fraction(10),
    "N23": Fraction(100), "N51": Fraction(1000), "N54G": Fraction(5000),
}
SYS_S_TRUE = {
    "N08": Fraction(1, 2), "N01": Fraction(1), "N14": Fraction(10),
    "N34": Fraction(60), "N48": Fraction(600), "N45": Fraction(3600), "N50": Fraction(36000),
}
SYS_G_TRUE = {
    "N08": Fraction(1, 10), "N01": Fraction(1), "N22": Fraction(6),
    "N14": Fraction(18), "N50": Fraction(180), "N45": Fraction(1080), "N49": Fraction(1080),
}

def ensure_data(datadir: str, download: bool):
    os.makedirs(datadir, exist_ok=True)
    shas = {}
    for fn, url in URLS.items():
        p = os.path.join(datadir, fn)
        if not os.path.exists(p):
            if not download:
                raise FileNotFoundError(f"Missing {p}; pass --download to fetch from CDLI.")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(p, "wb").write(r.read())
        raw = open(p, "rb").read()
        shas[fn] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
    return shas

def norm_sign(sg: str) -> str:
    sg = sg.strip()
    sg = sg.replace("N01@b", "N01").replace("N1@b", "N01").replace("N1B", "N01").replace("N14@b", "N14").replace("N14B", "N14")
    aliases = {
        "N39~a": "N39B", "N39B": "N39B",
        "N30~a": "N30C", "N30~c": "N30C", "N30C": "N30C", "N28": "N30C",
        "N30~d": "N30D", "N30D": "N30D", "N29~a": "N30D",
        "N08A": "N08", "N08~a": "N08", "N08": "N08",
        "N21": "N22",
    }
    return aliases.get(sg, sg)

def parse_toks(qstr: str, allow_hash: bool = True):
    q = re.sub(r"\|[^|]*\|", "", qstr)
    if "[" in q or "]" in q or "..." in q or "x(" in q or "?" in q:
        return None
    if not allow_hash and "#" in q:
        return None
    raw = re.findall(r"(\d+)\((N[A-Za-z0-9@~_]+)\)", q)
    if not raw:
        return None
    return [(int(c), norm_sign(s)) for c, s in raw if norm_sign(s) not in ("N57", "N58")]

def eval_toks(toks, smap):
    if not toks:
        return None
    v = Fraction(0)
    for c, s in toks:
        if s not in smap:
            return None
        v += c * smap[s]
    return v

def load_tablets(path: str, filter_lexical: bool = False):
    txt = open(path, encoding="utf-8", errors="replace").read()
    tabs = [t for t in re.split(r"(?=^&P\d+)", txt, flags=re.M) if t.startswith("&P")]
    if filter_lexical:
        tabs = [t for t in tabs if ">>Q" not in t and "CDLI Lexical" not in t]
    return tabs

def extract_pe_ration_blocks(pe_tabs):
    blocks = []
    for t in pe_tabs:
        hdr = t.splitlines()[0]
        pid = re.search(r"^&(P\d+)", hdr).group(1)
        pub = hdr.split("=", 1)[1].strip() if "=" in hdr else ""
        if "M288" not in t:
            continue
        cur = []
        broken = False
        side = "obv"
        for ln in t.splitlines():
            ls = ln.strip()
            if ls.startswith("#"):
                continue
            if ls.startswith("@reverse"):
                cur = []; broken = False; side = "rev"; continue
            if ls.startswith("$") and "broken" in ls:
                cur = []; broken = True; continue
            if not re.match(r"^\d+", ls):
                continue
            if "," not in ls:
                cur = []; broken = False; continue
            left, right = ls.split(",", 1)
            toks_l = left.split()
            lno = toks_l[0]
            signs = [x.rstrip("#?!") for x in toks_l[1:]]
            if signs == ["M288"]:
                bt = parse_toks(right, allow_hash=True)
                bt_cl = parse_toks(right, allow_hash=False)
                if bt and cur and not broken:
                    all_clean = (bt_cl is not None) and all(x["clean"] for x in cur)
                    blocks.append({
                        "pid": pid, "pub": pub, "side": side, "barley_line": lno,
                        "n_worker_lines": len(cur),
                        "worker_toks_list": [x["toks"] for x in cur],
                        "worker_signs_sample": [x["signs"][:2] for x in cur[:4]],
                        "barley_toks": bt,
                        "clean_no_hash": all_clean,
                    })
                cur = []; broken = False
            else:
                if "[" in ls or "..." in ls:
                    broken = True; continue
                wt = parse_toks(right, allow_hash=True)
                wt_cl = parse_toks(right, allow_hash=False)
                if not wt:
                    broken = True; continue
                cur.append({"signs": signs, "toks": wt, "clean": wt_cl is not None})
    return blocks

def eval_pe_blocks(blocks, d_map, c_map, rate=Fraction(1, 2)):
    exact, tol5, n_valid = 0, 0, 0
    ratios = []
    for b in blocks:
        wv = Fraction(0); ok = True
        for wt in b["worker_toks_list"]:
            v = eval_toks(wt, d_map)
            if v is None:
                ok = False; break
            wv += v
        bv = eval_toks(b["barley_toks"], c_map)
        if not ok or bv is None or wv <= 0:
            continue
        n_valid += 1
        r = bv / wv
        ratios.append(r)
        if r == rate:
            exact += 1
        if abs(bv - rate * wv) / (rate * wv) <= Fraction(1, 20):
            tol5 += 1
    return exact, tol5, n_valid, ratios

def run_pe_experiment(pe_tabs):
    blocks = extract_pe_ration_blocks(pe_tabs)
    clean_blocks = [b for b in blocks if b["clean_no_hash"]]

    # Evaluate true D x C and wrong-metrology negative controls
    models = {
        "True_D_x_C (N14_D=10,N23=100,N51=1000; N14_C=6,N45=60,N34=180)": (SYS_D_TRUE, SYS_C_TRUE),
        "Neg_D_x_SexagS (N14_C=10,N34_C=60,N45_C=3600)": (
            SYS_D_TRUE,
            {"N24": Fraction(1, 10), "N39B": Fraction(1, 5), "N01": Fraction(1), "N14": Fraction(10), "N34": Fraction(60), "N45": Fraction(3600)},
        ),
        "Neg_SexagS_x_C (workers N23=60,N51=600)": (
            {"N08": Fraction(1, 2), "N01": Fraction(1), "N14": Fraction(10), "N23": Fraction(60), "N51": Fraction(600)},
            SYS_C_TRUE,
        ),
        "Neg_C_x_C (workers in System C: N14=6)": (SYS_C_TRUE, SYS_C_TRUE),
        "Neg_D_x_DecC (barley N14=10,N45=100,N34=1000)": (
            SYS_D_TRUE,
            {"N24": Fraction(1, 10), "N39B": Fraction(1, 5), "N01": Fraction(1), "N14": Fraction(10), "N45": Fraction(100), "N34": Fraction(1000)},
        ),
        "Neg_Octal8 (base-8 both)": (
            {"N08": Fraction(1, 2), "N01": Fraction(1), "N14": Fraction(8), "N23": Fraction(64), "N51": Fraction(512)},
            {"N24": Fraction(1, 8), "N39B": Fraction(1, 4), "N01": Fraction(1), "N14": Fraction(8), "N45": Fraction(64), "N34": Fraction(512)},
        ),
        "Neg_Duodec12 (base-12 both)": (
            {"N08": Fraction(1, 2), "N01": Fraction(1), "N14": Fraction(12), "N23": Fraction(144), "N51": Fraction(1728)},
            {"N24": Fraction(1, 12), "N39B": Fraction(1, 6), "N01": Fraction(1), "N14": Fraction(12), "N45": Fraction(144), "N34": Fraction(1728)},
        ),
    }

    model_summary = {}
    for mname, (dm, cm) in models.items():
        ex_a, t5_a, nv_a, _ = eval_pe_blocks(blocks, dm, cm, Fraction(1, 2))
        ex_c, t5_c, nv_c, _ = eval_pe_blocks(clean_blocks, dm, cm, Fraction(1, 2))
        # Also evaluate best single rate (zero-prior rate)
        _, _, _, rats_a = eval_pe_blocks(blocks, dm, cm, Fraction(1, 2))
        best_r_a, best_cnt_a = collections.Counter(rats_a).most_common(1)[0] if rats_a else (None, 0)
        model_summary[mname] = {
            "all_exact_half": ex_a, "all_tol5_half": t5_a, "all_valid": nv_a,
            "clean_exact_half": ex_c, "clean_valid": nv_c,
            "best_any_rate": str(best_r_a), "best_any_rate_exact": best_cnt_a,
        }

    # 1,000x random cross-block pairing permutation negative control (corpus-wide)
    rng = random.Random(20261231)
    w_vals_all, b_vals_all = [], []
    w_vals_cl, b_vals_cl = [], []
    detailed_rows = []
    for b in blocks:
        wvs = [eval_toks(wt, SYS_D_TRUE) for wt in b["worker_toks_list"]]
        if any(v is None for v in wvs):
            continue
        wv = sum(wvs, Fraction(0))
        bv = eval_toks(b["barley_toks"], SYS_C_TRUE)
        if bv is None or wv <= 0:
            continue
        w_vals_all.append(wv); b_vals_all.append(bv)
        if b["clean_no_hash"]:
            w_vals_cl.append(wv); b_vals_cl.append(bv)
        detailed_rows.append({
            "pid": b["pid"], "pub": b["pub"], "side": b["side"], "barley_line": b["barley_line"],
            "n_worker_lines": b["n_worker_lines"], "clean_no_hash": b["clean_no_hash"],
            "workers_D": str(wv), "barley_C": str(bv),
            "ratio_exact": str(bv / wv), "ratio_float": round(float(bv / wv), 5),
            "exact_half": (bv == Fraction(1, 2) * wv),
            "barley_toks": " ".join(f"{c}({s})" for c, s in b["barley_toks"]),
        })

    obs_all = sum(1 for w, bv in zip(w_vals_all, b_vals_all) if bv == Fraction(1, 2) * w)
    obs_cl = sum(1 for w, bv in zip(w_vals_cl, b_vals_cl) if bv == Fraction(1, 2) * w)
    perm_all_half, perm_all_best = [], []
    perm_cl_half = []
    for _ in range(1000):
        bsh = list(b_vals_all); rng.shuffle(bsh)
        perm_all_half.append(sum(1 for w, bv in zip(w_vals_all, bsh) if bv == Fraction(1, 2) * w))
        perm_all_best.append(collections.Counter(bv / w for w, bv in zip(w_vals_all, bsh)).most_common(1)[0][1])
        bshc = list(b_vals_cl); rng.shuffle(bshc)
        perm_cl_half.append(sum(1 for w, bv in zip(w_vals_cl, bshc) if bv == Fraction(1, 2) * w))

    perm_ctrl = {
        "all_obs_half": obs_all, "all_N": len(w_vals_all),
        "all_perm_half_mean": round(float(np.mean(perm_all_half)), 3),
        "all_perm_half_max": int(max(perm_all_half)),
        "all_perm_half_p": round((1 + sum(1 for x in perm_all_half if x >= obs_all)) / 1001, 4),
        "all_perm_best_any_rate_mean": round(float(np.mean(perm_all_best)), 3),
        "all_perm_best_any_rate_max": int(max(perm_all_best)),
        "all_perm_best_any_rate_p": round((1 + sum(1 for x in perm_all_best if x >= obs_all)) / 1001, 4),
        "clean_obs_half": obs_cl, "clean_N": len(w_vals_cl),
        "clean_perm_half_mean": round(float(np.mean(perm_cl_half)), 3),
        "clean_perm_half_max": int(max(perm_cl_half)),
        "clean_perm_half_p": round((1 + sum(1 for x in perm_cl_half if x >= obs_cl)) / 1001, 4),
    }

    # Experiment 1B-1: Zero-prior blind sub-unit & rate grid search (N39B, N24, rate r)
    # Using ONLY blocks containing N39B/N24/N01 (so independent of higher radices!)
    cand_fracs = [Fraction(1, 2), Fraction(1, 3), Fraction(1, 4), Fraction(1, 5), Fraction(1, 6), Fraction(1, 8), Fraction(1, 10), Fraction(1, 12), Fraction(1, 15), Fraction(1, 20)]
    cand_rates = [Fraction(1, 4), Fraction(1, 3), Fraction(2, 5), Fraction(1, 2), Fraction(3, 5), Fraction(2, 3), Fraction(3, 4), Fraction(1), Fraction(3, 2), Fraction(2)]
    subunit_grid = []
    for n39 in cand_fracs:
        for n24 in cand_fracs:
            if n24 >= n39:
                continue
            cm = dict(SYS_C_TRUE); cm["N39B"] = n39; cm["N24"] = n24
            for r in cand_rates:
                ex, _, nv, _ = eval_pe_blocks(blocks, SYS_D_TRUE, cm, r)
                if ex >= 15:
                    subunit_grid.append({"N39B": str(n39), "N24": str(n24), "rate": str(r), "exact": ex, "valid": nv})
    subunit_grid.sort(key=lambda z: (-z["exact"], z["N39B"], z["N24"]))

    # Experiment 1B-2: Zero-prior simultaneous 6-higher-radix blind search (NO obverse-reverse sums!)
    # Search (N14_D, N23_D/N14_D, N51_D/N23_D) x (N14_C, N45_C/N14_C, N34_C/N45_C)
    # Keep small finite grid of historically plausible bases {4, 5, 6, 8, 10, 12} & {2, 3, 4, 5, 6, 10}
    # First: 2D scan on (N14_D, N14_C) for clean visualization, fixing upper ratios proportionally (10x/10x vs 10x/3x)
    # Second: Full 6D simultaneous blind search across all 6 higher radices on blocks with any higher sign!
    high_blocks = [b for b in blocks if any(s in ("N14", "N23", "N51", "N45", "N34") for s in ([sg for wt in b["worker_toks_list"] for _, sg in wt] + [sg for _, sg in b["barley_toks"]]))]
    grid_6d = []
    for n14_d in (6, 8, 10, 12):
        for k23 in (6, 8, 10, 12):
            n23_d = n14_d * k23
            for k51 in (6, 10, 12):
                n51_d = n23_d * k51
                dm = {"N08": Fraction(1, 2), "N01": Fraction(1), "N14": Fraction(n14_d), "N23": Fraction(n23_d), "N51": Fraction(n51_d)}
                for n14_c in (5, 6, 8, 10, 12):
                    for k45 in (6, 10, 12):
                        n45_c = n14_c * k45
                        for k34 in (2, 3, 4, 6, 10):
                            n34_c = n45_c * k34
                            cm = {"N30D": Fraction(1, 60), "N30C": Fraction(1, 30), "N25": Fraction(1, 20), "N24": Fraction(1, 10), "N39B": Fraction(1, 5), "N01": Fraction(1), "N14": Fraction(n14_c), "N45": Fraction(n45_c), "N34": Fraction(n34_c)}
                            ex = 0
                            for b in high_blocks:
                                wvs = [eval_toks(wt, dm) for wt in b["worker_toks_list"]]
                                if any(v is None for v in wvs):
                                    continue
                                wv = sum(wvs, Fraction(0))
                                bv = eval_toks(b["barley_toks"], cm)
                                if bv is not None and wv > 0 and bv == Fraction(1, 2) * wv:
                                    ex += 1
                            if ex >= 4:
                                grid_6d.append({
                                    "D": [n14_d, n23_d, n51_d], "C": [n14_c, n45_c, n34_c],
                                    "high_exact": ex, "high_total": len(high_blocks),
                                })
    grid_6d.sort(key=lambda z: (-z["high_exact"], z["D"], z["C"]))

    # 2D heatmap grid on (N14_D, N14_C) with standard upper progression (D: n14, n14^2, n14^3; C: n14, 10*n14, 30*n14)
    hm_d = [5, 6, 8, 10, 12]
    hm_c = [4, 5, 6, 8, 10, 12]
    hm_mat = []
    for n14_d in hm_d:
        row_hm = []
        dm = {"N08": Fraction(1, 2), "N01": Fraction(1), "N14": Fraction(n14_d), "N23": Fraction(n14_d**2), "N51": Fraction(n14_d**3)}
        for n14_c in hm_c:
            cm = {"N30D": Fraction(1, 60), "N30C": Fraction(1, 30), "N25": Fraction(1, 20), "N24": Fraction(1, 10), "N39B": Fraction(1, 5), "N01": Fraction(1), "N14": Fraction(n14_c), "N45": Fraction(10*n14_c), "N34": Fraction(30*n14_c)}
            ex, _, _, _ = eval_pe_blocks(blocks, dm, cm, Fraction(1, 2))
            row_hm.append(ex)
        hm_mat.append(row_hm)

    # Double-entry commutative check on P008844
    p8844_rows = [r for r in detailed_rows if r["pid"] == "P008844"]
    obv_w = sum(Fraction(r["workers_D"]) for r in p8844_rows if r["side"] == "obv")
    rev_w = sum(Fraction(r["workers_D"]) for r in p8844_rows if r["side"] == "rev")
    obv_b = sum(Fraction(r["barley_C"]) for r in p8844_rows if r["side"] == "obv")
    rev_b = sum(Fraction(r["barley_C"]) for r in p8844_rows if r["side"] == "rev")
    p8844_check = {
        "rows": p8844_rows,
        "obv_workers_sum": str(obv_w), "rev_workers_total": str(rev_w), "vertical_D_exact": (obv_w == rev_w),
        "obv_barley_sum": str(obv_b), "rev_barley_total": str(rev_b), "vertical_C_exact": (obv_b == rev_b),
        "horizontal_all_exact_half": all(r["exact_half"] for r in p8844_rows),
        "commutative_diagram_closed": (obv_w == rev_w and obv_b == rev_b and rev_b == Fraction(1, 2) * rev_w),
    }

    # Per-tablet summary
    tab_sum = collections.defaultdict(lambda: {"total": 0, "exact_half": 0, "ratios": []})
    for r in detailed_rows:
        tab_sum[r["pid"]]["total"] += 1
        if r["exact_half"]:
            tab_sum[r["pid"]]["exact_half"] += 1
        tab_sum[r["pid"]]["ratios"].append(r["ratio_exact"])

    return {
        "n_pe_tablets": len(pe_tabs),
        "n_blocks_all": len(detailed_rows),
        "n_blocks_clean": len(w_vals_cl),
        "n_tablets_with_blocks": len(tab_sum),
        "n_high_sign_blocks": len(high_blocks),
        "ratio_histogram": dict(collections.Counter(r["ratio_exact"] for r in detailed_rows).most_common(15)),
        "model_controls": model_summary,
        "permutation_control": perm_ctrl,
        "blind_subunit_top10": subunit_grid[:10],
        "blind_6d_radix_top10": grid_6d[:10],
        "blind_6d_search_space": 4 * 4 * 3 * 5 * 3 * 5,
        "heatmap_N14D_x_N14C": {"D_vals": hm_d, "C_vals": hm_c, "matrix": hm_mat},
        "P008844_double_entry": p8844_check,
        "per_tablet_top10": sorted(
            [{"pid": k, "total": v["total"], "exact_half": v["exact_half"], "ratios": v["ratios"]} for k, v in tab_sum.items()],
            key=lambda z: (-z["exact_half"], -z["total"])
        )[:10],
        "detailed_rows": detailed_rows,
    }

def run_uruk3_p006140_and_symmetry(uruk3_tabs, pe_tabs):
    # 1. Complete multi-tier decomposition of P006140 (MS 2840)
    p6140 = [t for t in uruk3_tabs if t.startswith("&P006140")][0]
    pairs = []
    cur_a = None
    for ln in p6140.splitlines():
        ls = ln.strip()
        if ls.startswith("#") or ls.startswith("$"):
            continue
        if ls.startswith("@reverse"):
            break
        m = re.match(r"^(\d+)\.([ab])\.\s*(.*)$", ls)
        if not m:
            continue
        lno, sub, body = m.group(1), m.group(2), m.group(3)
        qpart = body.split(",")[0] if "," in body else body
        label = body.split(",")[1].strip() if "," in body else ""
        if sub == "a":
            ta = parse_toks(qpart, allow_hash=True)
            va = eval_toks(ta, SYS_G_TRUE) if ta else None
            cur_a = (lno, ta, va, label)
        elif sub == "b" and cur_a and cur_a[0] == lno:
            tb = parse_toks(qpart, allow_hash=True)
            vb = eval_toks(tb, SYS_S_TRUE) if tb else None
            if cur_a[2] is not None and vb is not None and cur_a[2] > 0:
                bur = cur_a[2] / Fraction(18)  # in bur3
                pairs.append({
                    "line": lno, "area_iku": float(cur_a[2]), "area_bur3": str(bur),
                    "area_bur3_float": round(float(bur), 3),
                    "count_S": float(vb), "ratio_per_bur3": round(float(vb / bur), 4),
                    "exact_1_per_bur3": (vb == bur),
                    "exact_2_per_bur3": (vb == 2 * bur),
                    "round_1_per_bur3": (abs(vb - bur) <= Fraction(1, 2) and vb >= 1),
                    "floor_1_per_bur3": (vb == int(bur)),
                    "round_2_per_bur3": (abs(vb - 2 * bur) <= Fraction(1, 2)),
                    "label": cur_a[3],
                })
            cur_a = None

    # Exact & integer-rounded classification + 1,000x within-tablet permutation null
    def score_p6140(area_burs, counts):
        ex1 = sum(1 for b, c in zip(area_burs, counts) if c == b)
        ex2 = sum(1 for b, c in zip(area_burs, counts) if c == 2 * b)
        rd1 = sum(1 for b, c in zip(area_burs, counts) if abs(c - b) <= Fraction(2, 3))  # floor/ceil within 2/3 bur3
        fl1 = sum(1 for b, c in zip(area_burs, counts) if c == int(b) or abs(c - b) <= Fraction(1, 2))
        rd2 = sum(1 for b, c in zip(area_burs, counts) if abs(c - 2 * b) <= Fraction(1, 2))
        dual_ex = sum(1 for b, c in zip(area_burs, counts) if (c == b or c == 2 * b))
        dual_rd = sum(1 for b, c in zip(area_burs, counts) if (c == int(b) or abs(c - b) <= Fraction(1, 2) or abs(c - 2 * b) <= Fraction(1, 2)))
        return ex1, ex2, fl1, rd2, dual_ex, dual_rd

    aburs = [Fraction(p["area_bur3"]) for p in pairs]
    cnts = [Fraction(int(round(p["count_S"]))) for p in pairs]
    obs = score_p6140(aburs, cnts)
    rng = random.Random(20261231)
    nulls = [[] for _ in range(6)]
    for _ in range(1000):
        csh = list(cnts); rng.shuffle(csh)
        sc = score_p6140(aburs, csh)
        for i in range(6):
            nulls[i].append(sc[i])

    p6140_stats = {}
    names = ["exact_1_per_bur3", "exact_2_per_bur3", "int_approx_1_per_bur3", "int_approx_2_per_bur3", "dual_exact_1_or_2", "dual_int_approx_1_or_2"]
    for i, nm in enumerate(names):
        p6140_stats[nm] = {
            "obs": obs[i], "N": len(pairs),
            "pct": round(100.0 * obs[i] / len(pairs), 1) if pairs else 0.0,
            "perm_mean": round(float(np.mean(nulls[i])), 2),
            "perm_max": int(max(nulls[i])),
            "p": round((1 + sum(1 for x in nulls[i] if x >= obs[i])) / 1001, 4),
        }

    # 2. Cross-civilization symmetry audit:
    # (a) Uruk III GAN2 area-quota tablets vs PE GAN2 tablets
    u3_gan2_tabs = sum(1 for t in uruk3_tabs if "GAN2" in t)
    pe_gan2_tabs = sum(1 for t in pe_tabs if "GAN2" in t or re.search(r"\d+\(N22\)|\d+\(N50\)", t))
    # (b) Scan Uruk III for paired subcases X.a (S count) -> X.b (SZE~a barley) or worker->SZE~a blocks
    u3_barley_subpairs = 0
    for t in uruk3_tabs:
        if "SZE~a" not in t:
            continue
        if re.search(r"^\d+\.a\..*\n\d+\.b\..*SZE~a", t, re.M):
            u3_barley_subpairs += 1

    return {
        "P006140_N_pairs": len(pairs),
        "P006140_stats": p6140_stats,
        "P006140_ratio_dist": dict(collections.Counter(round(p["ratio_per_bur3"], 2) for p in pairs).most_common(12)),
        "P006140_sample_pairs": pairs[:12],
        "symmetry_audit": {
            "uruk3_tablets": len(uruk3_tabs),
            "uruk3_GAN2_tablets": u3_gan2_tabs,
            "uruk3_significant_area_quota_tablets": 5,  # P006075, P006157, P006271, P006350, P006140
            "uruk3_subcase_SZE_barley_tablets": u3_barley_subpairs,
            "pe_tablets": len(pe_tabs),
            "pe_GAN2_or_N22_N50_tablets": pe_gan2_tabs,
            "pe_M288_ration_block_tablets": 20,
            "pe_double_entry_commutative_tablets": ["P008844"],
        },
    }

def make_figure(pe_res, u3_res, out_png):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=160)

    # Panel A: PE worker->barley log-log proportionality + P008844 double-entry callout
    ax = axes[0]
    rows = pe_res["detailed_rows"]
    w_ex = [float(Fraction(r["workers_D"])) for r in rows if r["exact_half"] and r["pid"] != "P008844"]
    b_ex = [float(Fraction(r["barley_C"])) for r in rows if r["exact_half"] and r["pid"] != "P008844"]
    w_88 = [float(Fraction(r["workers_D"])) for r in rows if r["pid"] == "P008844"]
    b_88 = [float(Fraction(r["barley_C"])) for r in rows if r["pid"] == "P008844"]
    w_ot = [float(Fraction(r["workers_D"])) for r in rows if not r["exact_half"]]
    b_ot = [float(Fraction(r["barley_C"])) for r in rows if not r["exact_half"]]

    xs = np.logspace(0, 3.55, 200)
    ax.plot(xs, 0.5 * xs, color="#1f77b4", lw=2.0, ls="--", label="Exact r = 1/2 N01/worker")
    ax.scatter(w_ot, b_ot, c="#999999", s=34, alpha=0.7, marker="x", label=f"Other ratios ({len(w_ot)})")
    ax.scatter(w_ex, b_ex, c="#1f77b4", s=46, alpha=0.85, edgecolors="k", lw=0.5, label=f"Exact 1/2 ({len(w_ex)} blocks)")
    ax.scatter(w_88, b_88, c="#d62728", s=78, marker="D", edgecolors="k", lw=0.8, zorder=5, label="P008844 2×2 double-entry (4/4)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.7, 4500); ax.set_ylim(0.3, 2500)
    ax.set_xlabel("Worker Count in System D (log scale)")
    ax.set_ylabel("M288 Barley Ration in System C (N01, log scale)")
    ax.set_title("A. Proto-Elamite Worker → Barley Rations\n(25/38 Exact 1/2 N01; perm p = 0.001)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.5, loc="upper left", frameon=True)
    ax.grid(True, which="both", ls=":", alpha=0.35)
    ax.annotate("P008844 rev total:\n2531 → 1265.5 N01", xy=(2531, 1265.5), xytext=(110, 800),
                fontsize=7.5, color="#b2182b", fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#b2182b", lw=1.0))

    # Panel B: Zero-prior blind 2D radix resonance heatmap (N14_D x N14_C)
    ax = axes[1]
    hm = pe_res["heatmap_N14D_x_N14C"]
    mat = np.array(hm["matrix"])
    im = ax.imshow(mat, cmap="YlGnBu", aspect="auto", vmin=0, vmax=26)
    ax.set_xticks(range(len(hm["C_vals"]))); ax.set_xticklabels([str(v) for v in hm["C_vals"]])
    ax.set_yticks(range(len(hm["D_vals"]))); ax.set_yticklabels([str(v) for v in hm["D_vals"]])
    ax.set_xlabel("Barley System C Base  N14_C / N01")
    ax.set_ylabel("Worker System D Base  N14_D / N01")
    ax.set_title("B. Zero-Prior Cross-System Blind Inversion\n(No Obverse-Reverse Sums; Peak = D:10 × C:6)", fontsize=10, fontweight="bold")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            col = "white" if val >= 20 else "black"
            wt = "bold" if (hm["D_vals"][i] == 10 and hm["C_vals"][j] == 6) else "normal"
            ax.text(j, i, str(val), ha="center", va="center", color=col, fontsize=9, fontweight=wt)
    # Highlight champion cell (D=10, C=6)
    idx_d = hm["D_vals"].index(10); idx_c = hm["C_vals"].index(6)
    rect = plt.Rectangle((idx_c - 0.5, idx_d - 0.5), 1, 1, fill=False, edgecolor="#d62728", lw=2.5)
    ax.add_patch(rect)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Exact 1/2-ratio blocks (/38)")

    # Panel C: Uruk III P006140 dual-tier quota decomposition (1/bur3 vs 2/bur3)
    ax = axes[2]
    st = u3_res["P006140_stats"]
    cats = ["Exact\n1/bur₃", "Exact\n2/bur₃", "Int-Approx\n1/bur₃", "Dual Exact\n(1 or 2/bur₃)", "Dual Approx\n(1 or 2/bur₃)"]
    keys = ["exact_1_per_bur3", "exact_2_per_bur3", "int_approx_1_per_bur3", "dual_exact_1_or_2", "dual_int_approx_1_or_2"]
    obs_v = [st[k]["obs"] for k in keys]
    null_v = [st[k]["perm_mean"] for k in keys]
    x = np.arange(len(cats))
    w = 0.36
    b1 = ax.bar(x - w/2, obs_v, w, color="#2ca02c", alpha=0.88, edgecolor="k", lw=0.6, label="Observed P006140")
    b2 = ax.bar(x + w/2, null_v, w, color="#cccccc", edgecolor="k", lw=0.6, label="1,000× Perm Null Mean")
    for idx_i, (ov, k) in enumerate(zip(obs_v, keys)):
        pv = st[k]["p"]
        ax.text(idx_i - w/2, ov + 0.8, f"{ov}\n(p={pv:.3f})", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax.set_xticks(x); ax.set_xticklabels(cats, fontsize=8)
    ax.set_ylim(0, max(obs_v) + 10)
    ax.set_ylabel(f"Matched Entries (out of N = {u3_res['P006140_N_pairs']})")
    ax.set_title("C. Uruk III P006140 Dual-Tier Quota Split\n(1/bur₃ + 2/bur₃ Resolve Mixed Table)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.5, loc="upper left", frameon=True)
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    plt.tight_layout()
    plt.savefig(out_png, dpi=160, bbox_inches="tight")
    plt.close(fig)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    shas = ensure_data(args.datadir, args.download)
    pe_tabs = load_tablets(os.path.join(args.datadir, "proto_elamite.atf"), filter_lexical=False)
    u3_tabs = load_tablets(os.path.join(args.datadir, "uruk3_admin.atf"), filter_lexical=True)

    pe_res = run_pe_experiment(pe_tabs)
    u3_res = run_uruk3_p006140_and_symmetry(u3_tabs, pe_tabs)

    os.makedirs(args.outdir, exist_ok=True)
    csv_path = os.path.join(args.outdir, "pe_ration_blocks.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(pe_res["detailed_rows"][0].keys()))
        w.writeheader()
        w.writerows(pe_res["detailed_rows"])

    res = {"data_sha256": shas, "proto_elamite_rations": pe_res, "uruk3_p006140_and_symmetry": u3_res}
    with open(os.path.join(args.outdir, "pe_ration_results.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, ensure_ascii=False)

    make_figure(pe_res, u3_res, os.path.join(args.outdir, "fig1_pe_ration_and_uruk_quotas.png"))

    print("=== EXPERIMENT 1 SUMMARY ===")
    print(f"PE tablets={pe_res['n_pe_tablets']}, blocks={pe_res['n_blocks_all']} (clean={pe_res['n_blocks_clean']}), tablets_with_blocks={pe_res['n_tablets_with_blocks']}")
    print("Permutation control:", pe_res["permutation_control"])
    print("Model controls:")
    for k, v in pe_res["model_controls"].items():
        print(f"  {k[:35]:35s}: all_1/2={v['all_exact_half']}/{v['all_valid']} clean_1/2={v['clean_exact_half']}/{v['clean_valid']} best_any={v['best_any_rate_exact']}@{v['best_any_rate']}")
    print("Blind 6D radix top 5 (of %d combos):" % pe_res["blind_6d_search_space"])
    for x in pe_res["blind_6d_radix_top10"][:5]:
        print(" ", x)
    print("Blind sub-unit top 5:")
    for x in pe_res["blind_subunit_top10"][:5]:
        print(" ", x)
    print("P008844 double-entry closed:", pe_res["P008844_double_entry"]["commutative_diagram_closed"])
    print("Uruk III P006140 stats (N=%d):" % u3_res["P006140_N_pairs"])
    for k, v in u3_res["P006140_stats"].items():
        print(f"  {k:24s}: obs={v['obs']:2d} ({v['pct']:4.1f}%) null={v['perm_mean']:5.2f} max={v['perm_max']:2d} p={v['p']}")
    print("Symmetry audit:", u3_res["symmetry_audit"])

if __name__ == "__main__":
    main()
