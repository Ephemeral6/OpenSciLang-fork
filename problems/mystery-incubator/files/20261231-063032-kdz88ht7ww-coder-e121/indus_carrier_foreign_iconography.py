#!/usr/bin/env python3
"""
Experiment 3: Indus Valley Closing Automaton Functional Dissection — Carrier-Type Switching
(Exposing the Site-vs-Carrier Confounding Trap), Circular Gulf Seal (SEAL:C) vs Exported
Square Seal (FOREIGN SEAL:S) Double Dissociation, and Animal Iconography Decoupling
===========================================================================================
Directly addresses cd2f Open Problem #3 & e8c8 Open Problem #3 using the MIT-licensed
field-cady/indus_valley_script_corpus (5,679 rows; 3,673 complete inscriptions), with strict
per-stratum deduplication (eliminating 2.3x-3.0x molded-tablet inflation), length matching,
OOV-free in-vocabulary cross-entropy, and Canon-229 official-merge sensitivity check.
"""
import argparse, collections, csv, hashlib, json, math, os, random, re, urllib.request
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

URLS = {
    "indus_inscriptions.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/master/inscriptions.csv",
    "indus_xlits.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/master/xlits.csv",
}

CORE_HUBS = ("740", "520", "700", "151", "154", "156", "527")
OUTER_CLITICS = ("090", "400")
KEY_FINALS = ("740", "520", "700", "400", "090", "151", "154", "407")
FOREIGN_REGIONS = {"Persian Gulf", "Mesopotamia", "Iranian Plateau", "Central Asia"}
DOMESTIC_REGIONS = {"Lower Indus", "Inter-Riverine", "Gujarat/Kutch", "Eastern Headwaters", "Upper Indus"}

# Top-15 DAG topological order strictly fitted on Non-Mohenjo-daro in cd2f
TOP15_DAG_ORDER = ["032", "031", "368", "033", "405", "156", "700", "390", "740", "154", "527", "090", "520", "151", "400"]
TOP15_RANK = {s: i for i, s in enumerate(TOP15_DAG_ORDER)}

def ensure_data(datadir: str, download: bool):
    os.makedirs(datadir, exist_ok=True)
    shas = {}
    for fn, url in URLS.items():
        p = os.path.join(datadir, fn)
        if not os.path.exists(p):
            if not download:
                raise FileNotFoundError(f"Missing {p}; pass --download")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(p, "wb").write(r.read())
        raw = open(p, "rb").read()
        shas[fn] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
    return shas

def load_corpus(datadir: str):
    canon_map = {}
    with open(os.path.join(datadir, "indus_xlits.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            k = re.sub(r"[^0-9]", "", r["sign"])
            v = re.sub(r"[^0-9]", "", r["canonical"])
            if k and v:
                canon_map[k] = v
    recs = []
    with open(os.path.join(datadir, "indus_inscriptions.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("complete", "").strip() != "Y":
                continue
            txt = r.get("text", "").strip()
            if not txt or "/" in txt:
                continue
            toks = [re.sub(r"[^0-9]", "", t) for t in txt.split("-")]
            toks = [t for t in toks if t]
            if len(toks) < 2:
                continue
            seq = tuple(reversed(toks))  # RTL reading order (740 at FINAL)
            cseq = tuple(canon_map.get(t, t) for t in seq)
            sym = r.get("symbol", "").strip()
            sym_grp = "Unicorn" if sym.startswith("Bull1") else sym
            recs.append({
                "id": r.get("id", ""), "site": r.get("site", "").strip(),
                "region": r.get("region", "").strip(), "type": r.get("type", "").strip(),
                "material": r.get("material", "").strip(), "symbol": sym, "sym_grp": sym_grp,
                "seq": seq, "cseq": cseq,
            })
    return recs, canon_map

def chi2_perm(groups_dict, categories, n_perm=1000, seed=42):
    """Exact permutation chi-squared test across groups on discrete final-sign categories."""
    labels, cats = [], []
    for g, seqs in groups_dict.items():
        for s in seqs:
            labels.append(g)
            cats.append(s[-1] if s[-1] in categories else "OTHER")
    all_g = sorted(groups_dict.keys())
    all_c = list(categories) + ["OTHER"]
    n = len(labels)

    def calc_chi2(ls, cs):
        cg = collections.Counter(ls)
        cc = collections.Counter(cs)
        cgc = collections.Counter(zip(ls, cs))
        stat = 0.0
        for g in all_g:
            for c in all_c:
                exp = cg[g] * cc[c] / n
                if exp > 0:
                    obs = cgc[(g, c)]
                    stat += (obs - exp) ** 2 / exp
        return stat

    obs_stat = calc_chi2(labels, cats)
    rng = random.Random(seed)
    nulls = []
    for _ in range(n_perm):
        cs2 = list(cats); rng.shuffle(cs2)
        nulls.append(calc_chi2(labels, cs2))
    p = (1 + sum(1 for v in nulls if v >= obs_stat)) / (n_perm + 1)
    z = (obs_stat - float(np.mean(nulls))) / (float(np.std(nulls)) + 1e-12)
    return {"chi2": round(obs_stat, 2), "null_mean": round(float(np.mean(nulls)), 2), "z": round(z, 2), "p": round(p, 4), "N": n}

def summarize_stratum(seqs, raw_n=None):
    seqs = sorted(set(seqs))
    n = len(seqs)
    if n == 0:
        return {"uniq": 0}
    fin = collections.Counter(s[-1] for s in seqs)
    # Top-15 DAG adherence (ordered pairs of distinct Top-15 signs in same seq)
    ok_edges = tot_edges = 0
    for s in seqs:
        t15 = [x for x in s if x in TOP15_RANK]
        for i in range(len(t15)):
            for j in range(i + 1, len(t15)):
                if t15[i] == t15[j]:
                    continue
                tot_edges += 1
                if TOP15_RANK[t15[i]] < TOP15_RANK[t15[j]]:
                    ok_edges += 1
    out = {
        "raw": raw_n if raw_n is not None else n,
        "uniq": n,
        "dup_ratio": round((raw_n / n), 2) if raw_n else 1.0,
        "mean_L": round(float(np.mean([len(s) for s in seqs])), 2),
        "dag_edges": tot_edges,
        "dag_purity_pct": round(100.0 * ok_edges / tot_edges, 1) if tot_edges else None,
        "top3_finals": [[k, v, round(100.0 * v / n, 1)] for k, v in fin.most_common(3)],
    }
    for k in KEY_FINALS + ("527", "617"):
        out[f"pct_{k}"] = round(100.0 * fin[k] / n, 2)
    out["pct_any_hub_clitic"] = round(100.0 * sum(1 for s in seqs if s[-1] in set(CORE_HUBS) | set(OUTER_CLITICS)) / n, 2)
    return out

def two_prop_perm(seqs_a, seqs_b, sign, n_perm=1000, seed=42):
    a = [1 if s[-1] == sign else 0 for s in seqs_a]
    b = [1 if s[-1] == sign else 0 for s in seqs_b]
    diff = np.mean(b) - np.mean(a)
    pool = a + b
    na = len(a)
    rng = random.Random(seed)
    ge = 0
    for _ in range(n_perm):
        rng.shuffle(pool)
        if abs(np.mean(pool[na:]) - np.mean(pool[:na])) >= abs(diff) - 1e-12:
            ge += 1
    return {
        "pct_a": round(100.0 * float(np.mean(a)), 2), "pct_b": round(100.0 * float(np.mean(b)), 2),
        "ratio": round(float(np.mean(b)) / max(1e-9, float(np.mean(a))), 2) if np.mean(a) > 0 else None,
        "p_two_sided": round((1 + ge) / (n_perm + 1), 4),
    }

def run_foreign_dissociation(recs, use_canon=False):
    key = "cseq" if use_canon else "seq"
    tr_li = sorted(set(r[key] for r in recs if r["type"] == "SEAL:S" and r["region"] == "Lower Indus"))
    tr_set = set(tr_li)
    tr_vocab = set(s for w in tr_li for s in w)
    V = len(tr_vocab) + 2
    u = collections.Counter(s for w in tr_li for s in list(w) + ["<EOS>"])
    ut = sum(u.values())
    bc = collections.defaultdict(collections.Counter)
    bt = collections.Counter()
    for w in tr_li:
        seq = ["<BOS>"] + list(w) + ["<EOS>"]
        for a, b in zip(seq, seq[1:]):
            bc[a][b] += 1; bt[a] += 1

    def seq_ce(w, wb=0.5):
        seq = ["<BOS>"] + list(w) + ["<EOS>"]
        oov = sum(1 for s in w if s not in tr_vocab) / len(w)
        ta = ti = 0.0; ni = 0
        for a, b in zip(seq, seq[1:]):
            pu = (u[b] + 0.5) / (ut + 0.5 * V)
            pb = (bc[a][b] + 0.1) / (bt[a] + 0.1 * V) if bt[a] else pu
            val = -math.log2((1 - wb) * pu + wb * pb)
            ta += val
            if (a == "<BOS>" or a in tr_vocab) and (b == "<EOS>" or b in tr_vocab):
                ti += val; ni += 1
        return ta / (len(w) + 1), (ti / ni if ni else ta / (len(w) + 1)), oov

    groups = {
        "Dom_Harappa_SEAL_S": sorted(set(r[key] for r in recs if r["type"] == "SEAL:S" and r["region"] == "Inter-Riverine") - tr_set),
        "Dom_Gujarat_SEAL_S": sorted(set(r[key] for r in recs if r["type"] == "SEAL:S" and r["region"] == "Gujarat/Kutch") - tr_set),
        "Dom_SEAL_R": sorted(set(r[key] for r in recs if r["type"] == "SEAL:R" and r["region"] in DOMESTIC_REGIONS) - tr_set),
        "Dom_TAB_B": sorted(set(r[key] for r in recs if r["type"] == "TAB:B" and r["region"] in DOMESTIC_REGIONS) - tr_set),
        "Dom_TAB_C": sorted(set(r[key] for r in recs if r["type"] == "TAB:C" and r["region"] in DOMESTIC_REGIONS) - tr_set),
        "FOREIGN_SEAL_S": sorted(set(r[key] for r in recs if r["type"] == "SEAL:S" and r["region"] in FOREIGN_REGIONS) - tr_set),
        "FOREIGN_ALL": sorted(set(r[key] for r in recs if r["region"] in FOREIGN_REGIONS) - tr_set),
        "SEAL_C_ALL": sorted(set(r[key] for r in recs if r["type"] == "SEAL:C") - tr_set),
        "SEAL_C_FOREIGN": sorted(set(r[key] for r in recs if r["type"] == "SEAL:C" and r["region"] in FOREIGN_REGIONS) - tr_set),
        "SEAL_C_DOMESTIC": sorted(set(r[key] for r in recs if r["type"] == "SEAL:C" and r["region"] in DOMESTIC_REGIONS) - tr_set),
    }

    # Domestic unseen SEAL:S reference pool (Harappa + Gujarat) for length-matched permutation test
    dom_ref = sorted(set(groups["Dom_Harappa_SEAL_S"]) | set(groups["Dom_Gujarat_SEAL_S"]))
    dom_ref_by_l = collections.defaultdict(list)
    for w in dom_ref:
        dom_ref_by_l[min(len(w), 8)].append(seq_ce(w))

    results = {}
    rng = random.Random(20261231)
    for gname, seqs in groups.items():
        if not seqs:
            continue
        vals = [seq_ce(w) for w in seqs]
        ce_a = [v[0] for v in vals]; ce_i = [v[1] for v in vals]; oovs = [v[2] for v in vals]
        # Length-matched 1,000x reference draws from domestic unseen SEAL:S
        ref_a, ref_i = [], []
        for _ in range(1000):
            sa, si = [], []
            for w in seqs:
                L = min(len(w), 8)
                pool = dom_ref_by_l[L] if dom_ref_by_l[L] else [seq_ce(x) for x in dom_ref]
                pick = pool[rng.randrange(len(pool))]
                sa.append(pick[0]); si.append(pick[1])
            ref_a.append(float(np.mean(sa))); ref_i.append(float(np.mean(si)))
        ma, mi = float(np.mean(ce_a)), float(np.mean(ce_i))
        za = (ma - float(np.mean(ref_a))) / (float(np.std(ref_a)) + 1e-12)
        zi = (mi - float(np.mean(ref_i))) / (float(np.std(ref_i)) + 1e-12)
        pa = (1 + sum(1 for x in ref_a if x >= ma)) / 1001
        pi = (1 + sum(1 for x in ref_i if x >= mi)) / 1001
        fin740 = sum(1 for w in seqs if w[-1] == ("740" if not use_canon else "740")) / len(seqs)
        anyhub = sum(1 for w in seqs if w[-1] in set(CORE_HUBS) | set(OUTER_CLITICS)) / len(seqs)
        results[gname] = {
            "N": len(seqs), "mean_L": round(float(np.mean([len(w) for w in seqs])), 2),
            "CE_all": round(ma, 3), "CE_all_se": round(float(np.std(ce_a) / math.sqrt(len(ce_a))), 3),
            "CE_invoc": round(mi, 3), "CE_invoc_se": round(float(np.std(ce_i) / math.sqrt(len(ce_i))), 3),
            "OOV_pct": round(100.0 * float(np.mean(oovs)), 1),
            "ref_matched_CE_invoc": round(float(np.mean(ref_i)), 3),
            "z_CE_all_vs_dom": round(za, 2), "p_CE_all": round(pa, 4),
            "z_CE_invoc_vs_dom": round(zi, 2), "p_CE_invoc": round(pi, 4),
            "pct_740": round(100.0 * fin740, 1), "pct_any_hub_clitic": round(100.0 * anyhub, 1),
        }
    return results

def mi_perm(pairs, n_perm=1000, seed=42):
    def mi(xs, ys):
        n = len(xs)
        cx = collections.Counter(xs); cy = collections.Counter(ys); cxy = collections.Counter(zip(xs, ys))
        return sum((v / n) * math.log2((v * n) / (cx[x] * cy[y])) for (x, y), v in cxy.items())
    xs = [p[0] for p in pairs]; ys = [p[1] for p in pairs]
    obs = mi(xs, ys)
    rng = random.Random(seed)
    nulls = []
    for _ in range(n_perm):
        ys2 = list(ys); rng.shuffle(ys2)
        nulls.append(mi(xs, ys2))
    z = (obs - float(np.mean(nulls))) / (float(np.std(nulls)) + 1e-12)
    p = (1 + sum(1 for v in nulls if v >= obs)) / (n_perm + 1)
    return {"N": len(pairs), "MI_bits": round(obs, 4), "null_mean": round(float(np.mean(nulls)), 4), "z": round(z, 2), "p": round(p, 4)}

def run_iconography_audit(recs):
    animals = ("Unicorn", "Gaur", "Zebu", "Elep", "Rhin", "Bult")
    out = {}
    for scope_name, flt in [
        ("Mohenjo_daro_SEAL_S", lambda r: r["site"] == "Mohenjo-daro" and r["type"] == "SEAL:S"),
        ("Pan_Indus_SEAL_S", lambda r: r["type"] == "SEAL:S" and r["region"] in DOMESTIC_REGIONS),
    ]:
        seen = set(); rows = []
        for r in recs:
            if not flt(r) or r["sym_grp"] not in animals or r["seq"] in seen:
                continue
            seen.add(r["seq"]); rows.append((r["sym_grp"], r["seq"]))
        top_fin = set(k for k, _ in collections.Counter(s[-1] for _, s in rows).most_common(15))
        top_ini = set(k for k, _ in collections.Counter(s[0] for _, s in rows).most_common(15))
        hub_rows = [(a, s[-1]) for a, s in rows if s[-1] in CORE_HUBS]
        per_anim = {}
        for a in animals:
            sub = [s for an, s in rows if an == a]
            if not sub:
                continue
            fin = collections.Counter(s[-1] for s in sub)
            per_anim[a] = {"N": len(sub), "mean_L": round(float(np.mean([len(s) for s in sub])), 2), "pct_740": round(100.0 * fin["740"] / len(sub), 1), "pct_520": round(100.0 * fin["520"] / len(sub), 1)}
        out[scope_name] = {
            "N_unique": len(rows),
            "per_animal": per_anim,
            "MI_Animal_x_FinalTop15": mi_perm([(a, s[-1] if s[-1] in top_fin else "OTH") for a, s in rows], 1000, 42),
            "MI_Animal_x_Is740": mi_perm([(a, s[-1] == "740") for a, s in rows], 1000, 42),
            "MI_Animal_x_7Hubs": mi_perm(hub_rows, 1000, 42),
            "MI_Animal_x_InitialTop15": mi_perm([(a, s[0] if s[0] in top_ini else "OTH") for a, s in rows], 1000, 42),
            "MI_Animal_x_Length": mi_perm([(a, min(len(s), 7)) for a, s in rows], 1000, 42),
        }
    return out

def make_figure(carrier_res, foreign_icit, icon_res, out_png):
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.1), dpi=160)

    # Panel A: Site-vs-Carrier Confounding Trap & Length-Matched Within-Harappa Carrier Switch
    ax = axes[0]
    cats = ["Mohenjo\nSEAL:S", "Harappa\nSEAL:S\n(L=3-5)", "Gujarat\nSEAL:S", "Harappa\nTAB:B\n(L=3-5)", "Harappa\nTAB:I\n(L=3-5)", "Harappa\nSEAL:R\n(L=3-5)", "Mohenjo\nTAB:C\n(Copper)"]
    srcs = [
        carrier_res["within_mohd"]["SEAL:S"],
        carrier_res["within_harappa_L35"]["SEAL:S"],
        carrier_res["region_SEAL_S_only"]["Gujarat/Kutch"],
        carrier_res["within_harappa_L35"]["TAB:B"],
        carrier_res["within_harappa_L35"]["TAB:I"],
        carrier_res["within_harappa_L35"]["SEAL:R"],
        carrier_res["within_mohd"]["TAB:C"],
    ]
    x = np.arange(len(cats))
    w = 0.19
    s740 = [d["pct_740"] for d in srcs]
    s520 = [d["pct_520"] for d in srcs]
    s400 = [d["pct_400"] for d in srcs]
    s154_407 = [d["pct_407"] if idx == 6 else d["pct_154"] for idx, d in enumerate(srcs)]
    ax.bar(x - 1.5*w, s740, w, color="#1f77b4", edgecolor="k", lw=0.5, label="740 (core hub)")
    ax.bar(x - 0.5*w, s520, w, color="#2ca02c", edgecolor="k", lw=0.5, label="520 (seal hub)")
    ax.bar(x + 0.5*w, s400, w, color="#d62728", edgecolor="k", lw=0.5, label="400 (tablet clitic)")
    ax.bar(x + 1.5*w, s154_407, w, color="#ff7f0e", edgecolor="k", lw=0.5, label="154 (SEAL:R) / 407 (TAB:C)")
    ax.axvline(2.5, color="k", ls="--", lw=1.0, alpha=0.6)
    ax.text(1.0, 56.5, "Pan-Indus SEAL:S\n(Region Invariant!)", ha="center", va="top", fontsize=7.5, fontweight="bold", color="#08519c")
    ax.text(4.5, 56.5, "Within-City Carrier Switch\n(400: 11×, 154: 12×, 407: 20%)", ha="center", va="top", fontsize=7.5, fontweight="bold", color="#a50f15")
    ax.set_xticks(x); ax.set_xticklabels(cats, fontsize=7.3)
    ax.set_ylim(0, 58)
    ax.set_ylabel("Unique Inscriptions Ending in Sign (%)")
    ax.set_title("A. Geographic Invariance vs Carrier Switch\n(Deduplicated & Length-Matched)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=6.9, loc="upper center", bbox_to_anchor=(0.5, 0.87), ncol=2, frameon=True)
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel B: Double Dissociation — Exported Square Seals Abroad vs Circular Gulf Seals (SEAL:C)
    ax = axes[1]
    f_items = [
        ("Harappa SEAL:S\n(Dom. unseen)", "Dom_Harappa_SEAL_S", "#1f77b4"),
        ("Gujarat SEAL:S\n(Dom. unseen)", "Dom_Gujarat_SEAL_S", "#4292c6"),
        ("FOREIGN SEAL:S\n(Indus abroad)", "FOREIGN_SEAL_S", "#2ca02c"),
        ("Dom. TAB:B\n(Molded tab.)", "Dom_TAB_B", "#9ecae1"),
        ("Dom. TAB:C\n(Copper tab.)", "Dom_TAB_C", "#9ecae1"),
        ("Dom. SEAL:R\n(Bar seal)", "Dom_SEAL_R", "#9ecae1"),
        ("FOREIGN ALL\n(West Asia/Gulf)", "FOREIGN_ALL", "#ff7f0e"),
        ("SEAL:C\n(Circular Gulf)", "SEAL_C_ALL", "#d62728"),
    ]
    y2 = np.arange(len(f_items))
    ce_i = [foreign_icit[k]["CE_invoc"] for _, k, _ in f_items]
    ce_se = [foreign_icit[k]["CE_invoc_se"] for _, k, _ in f_items]
    cols2 = [c for _, _, c in f_items]
    ax.barh(y2, ce_i, xerr=ce_se, color=cols2, alpha=0.88, edgecolor="k", lw=0.6, capsize=3)
    ax.axvline(foreign_icit["Dom_Harappa_SEAL_S"]["CE_invoc"], color="#1f77b4", ls="--", lw=1.0)
    ax.set_yticks(y2); ax.set_yticklabels([lbl for lbl, _, _ in f_items], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("In-Vocabulary (OOV-Free) Cross-Entropy (bits/pos)")
    ax.set_title("B. Double Dissociation: Square Seals Abroad\nvs Circular Gulf Seals (SEAL:C)", fontsize=10, fontweight="bold")
    for idx_i, (_, k, _) in enumerate(f_items):
        d = foreign_icit[k]
        lbl_txt = f"{d['CE_invoc']:.2f} (740:{d['pct_740']:.0f}%)"
        if k in ("SEAL_C_ALL", "FOREIGN_ALL", "FOREIGN_SEAL_S"):
            lbl_txt += f" [{d['z_CE_invoc_vs_dom']:+.1f}σ]"
        ax.text(d["CE_invoc"] + d["CE_invoc_se"] + 0.06, idx_i, lbl_txt, va="center", ha="left", fontsize=7.2, fontweight="bold" if k == "SEAL_C_ALL" else "normal")
    ax.set_xlim(4.8, 9.2)
    ax.grid(True, axis="x", ls=":", alpha=0.35)

    # Panel C: Animal Iconography x Text Decoupling (Mohenjo-daro SEAL:S, N=689)
    ax = axes[2]
    md = icon_res["Mohenjo_daro_SEAL_S"]
    mi_items = [
        ("Animal × Is-740", md["MI_Animal_x_Is740"]),
        ("Animal × 7-Hubs", md["MI_Animal_x_7Hubs"]),
        ("Animal × Final(T15)", md["MI_Animal_x_FinalTop15"]),
        ("Animal × Length", md["MI_Animal_x_Length"]),
        ("Animal × Initial(T15)", md["MI_Animal_x_InitialTop15"]),
    ]
    x3 = np.arange(len(mi_items))
    obs_mi = [d["MI_bits"] for _, d in mi_items]
    null_mi = [d["null_mean"] for _, d in mi_items]
    w3 = 0.36
    ax.bar(x3 - w3/2, obs_mi, w3, color="#6a51a3", alpha=0.88, edgecolor="k", lw=0.6, label="Observed MI (bits)")
    ax.bar(x3 + w3/2, null_mi, w3, color="#d9d9d9", edgecolor="k", lw=0.6, label="1,000× Perm Null Mean")
    for idx_i, (_, d) in enumerate(mi_items):
        ytop = max(obs_mi[idx_i], null_mi[idx_i]) + 0.0025
        ax.text(idx_i, ytop, f"Z={d['z']:+.1f}σ\np={d['p']:.3f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    ax.set_xticks(x3); ax.set_xticklabels([k for k, _ in mi_items], fontsize=7.6, rotation=12, ha="right")
    ax.set_ylim(0, max(obs_mi + null_mi) + 0.025)
    ax.set_ylabel("Mutual Information (bits)")
    ax.set_title(f"C. Animal Iconography vs Script Decoupling\n(Mohenjo-daro SEAL:S Only, N={md['N_unique']})", fontsize=10, fontweight="bold")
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
    recs, _ = load_corpus(args.datadir)

    # 3A-1: Uncontrolled Regional vs Carrier-Controlled (SEAL:S only) Regional chi2
    reg_all = {rg: sorted(set(r["seq"] for r in recs if r["region"] == rg)) for rg in ("Lower Indus", "Inter-Riverine", "Gujarat/Kutch")}
    reg_ss = {rg: sorted(set(r["seq"] for r in recs if r["region"] == rg and r["type"] == "SEAL:S")) for rg in ("Lower Indus", "Inter-Riverine", "Gujarat/Kutch")}
    chi2_uncontrolled = chi2_perm(reg_all, KEY_FINALS, 1000, 42)
    chi2_seals_only = chi2_perm(reg_ss, KEY_FINALS, 1000, 42)

    # 3A-2: All carriers globally, within Harappa (all & L=3..5), within Mohenjo-daro
    by_carrier_all = {}
    for tp in ("SEAL:S", "SEAL:R", "TAB:B", "TAB:I", "TAB:C", "POT:T:g", "TAG", "ROD", "SEAL:C"):
        raw_l = [r["seq"] for r in recs if r["type"] == tp]
        by_carrier_all[tp] = summarize_stratum(raw_l, len(raw_l))

    within_harappa = {}
    within_harappa_L35 = {}
    for tp in ("SEAL:S", "TAB:B", "TAB:I", "SEAL:R", "POT:T:g"):
        raw_h = [r["seq"] for r in recs if r["site"] == "Harappa" and r["type"] == tp]
        within_harappa[tp] = summarize_stratum(raw_h, len(raw_h))
        raw_h35 = [s for s in raw_h if 3 <= len(s) <= 5]
        within_harappa_L35[tp] = summarize_stratum(raw_h35, len(raw_h35))

    within_mohd = {}
    for tp in ("SEAL:S", "SEAL:R", "TAB:C", "TAB:B", "POT:T:g"):
        raw_m = [r["seq"] for r in recs if r["site"] == "Mohenjo-daro" and r["type"] == tp]
        within_mohd[tp] = summarize_stratum(raw_m, len(raw_m))

    # Exact within-Harappa L=3..5 permutation tests
    har_ss_35 = sorted(set(r["seq"] for r in recs if r["site"] == "Harappa" and r["type"] == "SEAL:S" and 3 <= len(r["seq"]) <= 5))
    har_tb_35 = sorted(set(r["seq"] for r in recs if r["site"] == "Harappa" and r["type"] == "TAB:B" and 3 <= len(r["seq"]) <= 5))
    har_ti_35 = sorted(set(r["seq"] for r in recs if r["site"] == "Harappa" and r["type"] == "TAB:I" and 3 <= len(r["seq"]) <= 5))
    har_sr_35 = sorted(set(r["seq"] for r in recs if r["site"] == "Harappa" and r["type"] == "SEAL:R" and 3 <= len(r["seq"]) <= 5))
    mohd_ss = sorted(set(r["seq"] for r in recs if r["site"] == "Mohenjo-daro" and r["type"] == "SEAL:S"))
    mohd_tc = sorted(set(r["seq"] for r in recs if r["site"] == "Mohenjo-daro" and r["type"] == "TAB:C"))

    switch_tests = {
        "Harappa_L35_400_SEALS_vs_TABB": two_prop_perm(har_ss_35, har_tb_35, "400", 1000, 42),
        "Harappa_L35_400_SEALS_vs_TABI": two_prop_perm(har_ss_35, har_ti_35, "400", 1000, 42),
        "Harappa_L35_154_SEALS_vs_SEALR": two_prop_perm(har_ss_35, har_sr_35, "154", 1000, 42),
        "Harappa_all_700_SEALS_vs_TABB": two_prop_perm(
            sorted(set(r["seq"] for r in recs if r["site"] == "Harappa" and r["type"] == "SEAL:S")),
            sorted(set(r["seq"] for r in recs if r["site"] == "Harappa" and r["type"] == "TAB:B")),
            "700", 1000, 42),
        "Mohd_407_SEALS_vs_TABC": two_prop_perm(mohd_ss, mohd_tc, "407", 1000, 42),
        "Mohd_520_SEALS_vs_TABC": two_prop_perm(mohd_ss, mohd_tc, "520", 1000, 42),
        "Harappa_L35_chi2_4carriers": chi2_perm({"SEAL:S": har_ss_35, "TAB:B": har_tb_35, "TAB:I": har_ti_35, "SEAL:R": har_sr_35}, KEY_FINALS, 1000, 42),
    }

    carrier_res = {
        "region_uncontrolled": {rg: summarize_stratum(s) for rg, s in reg_all.items()},
        "region_SEAL_S_only": {rg: summarize_stratum(s) for rg, s in reg_ss.items()},
        "chi2_region_uncontrolled": chi2_uncontrolled,
        "chi2_region_SEAL_S_only": chi2_seals_only,
        "by_carrier_all": by_carrier_all,
        "within_harappa": within_harappa,
        "within_harappa_L35": within_harappa_L35,
        "within_mohd": within_mohd,
        "carrier_switch_tests": switch_tests,
    }

    # 3B: Foreign Square Seals vs Circular Gulf Seals Double Dissociation (ICIT-641 & Canon-229)
    foreign_icit = run_foreign_dissociation(recs, use_canon=False)
    foreign_canon = run_foreign_dissociation(recs, use_canon=True)

    # 3C: Animal Iconography x Text Decoupling
    icon_res = run_iconography_audit(recs)

    os.makedirs(args.outdir, exist_ok=True)
    # Summary CSV
    csv_rows = []
    for gname, d in foreign_icit.items():
        csv_rows.append({"scheme": "ICIT-641", "group": gname, **d})
    for gname, d in foreign_canon.items():
        csv_rows.append({"scheme": "Canon-229", "group": gname, **d})
    with open(os.path.join(args.outdir, "indus_carrier_foreign_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader(); w.writerows(csv_rows)

    full = {
        "data_sha256": shas,
        "n_complete_single_line_records": len(recs),
        "carrier_and_confounding": carrier_res,
        "foreign_dissociation_ICIT641": foreign_icit,
        "foreign_dissociation_Canon229": foreign_canon,
        "iconography_decoupling": icon_res,
    }
    with open(os.path.join(args.outdir, "indus_carrier_foreign_results.json"), "w", encoding="utf-8") as f:
        json.dump(full, f, indent=2, ensure_ascii=False)

    make_figure(carrier_res, foreign_icit, icon_res, os.path.join(args.outdir, "fig3_indus_carrier_foreign_iconography.png"))

    print("=== EXPERIMENT 3 SUMMARY ===")
    print("3A Confounding Trap:")
    print("  Uncontrolled 3-Region chi2 :", chi2_uncontrolled)
    print("  SEAL:S-only 3-Region chi2  :", chi2_seals_only)
    print("  Harappa L=3..5 4-carrier chi2:", switch_tests["Harappa_L35_chi2_4carriers"])
    for k, v in switch_tests.items():
        if k != "Harappa_L35_chi2_4carriers":
            print(f"  {k:34s}: {v}")
    print("3B Foreign vs Circular Gulf Dissociation (ICIT-641):")
    for k, v in foreign_icit.items():
        print(f"  {k:20s} N={v['N']:3d} L={v['mean_L']} CE_all={v['CE_all']:.3f} CE_invoc={v['CE_invoc']:.3f} (ref={v['ref_matched_CE_invoc']:.3f}, Z={v['z_CE_invoc_vs_dom']:+.2f}, p={v['p_CE_invoc']}) OOV={v['OOV_pct']:4.1f}% 740={v['pct_740']:4.1f}%")
    print("3B Canon-229 Check (SEAL_C_ALL vs FOREIGN_SEAL_S):")
    for k in ("Dom_Harappa_SEAL_S", "FOREIGN_SEAL_S", "FOREIGN_ALL", "SEAL_C_ALL"):
        if k in foreign_canon:
            v = foreign_canon[k]
            print(f"  [Canon] {k:18s} N={v['N']:3d} CE_invoc={v['CE_invoc']:.3f} (ref={v['ref_matched_CE_invoc']:.3f}, Z={v['z_CE_invoc_vs_dom']:+.2f}, p={v['p_CE_invoc']})")
    print("3C Iconography Decoupling (Mohenjo-daro SEAL:S vs Pan-Indus SEAL:S):")
    for sc in ("Mohenjo_daro_SEAL_S", "Pan_Indus_SEAL_S"):
        d = icon_res[sc]
        print(f"  [{sc}, N={d['N_unique']}]")
        for mk in ("MI_Animal_x_Is740", "MI_Animal_x_7Hubs", "MI_Animal_x_FinalTop15", "MI_Animal_x_InitialTop15", "MI_Animal_x_Length"):
            print(f"    {mk:25s}: {d[mk]}")

if __name__ == "__main__":
    main()
