#!/usr/bin/env python3
"""Independent verification of legacy-5a6c91dae7cb (rlmrf-1-15 & 22 RLMRF rules).

Live-fetches the 3 root primary files plus the 14 folds' best_train_matrix.csv,
best_test_matrix.csv, best_selected_train_mtx.csv, train_set.csv, test_set.csv
(and key best_rules.txt / best_rule_code.txt snippets) from
Wang-Group/Reasoning-Language-Model-as-Rule-Finder@66cee5ac0d371d78e16ff625de4d83f211c11bd0.
Computes exact rational two-sided Fisher & MWU (DP with ties) via fractions.Fraction,
Welch t/p via 50-digit mpmath.betainc, Holm & BH (m=22), duplicate collapse,
held-out exposure, opposite-sign conflicts, and 12-6 sensitivity expansions.
"""
from __future__ import annotations

import csv
import hashlib
import io
import math
import statistics
import urllib.request
from fractions import Fraction
from typing import Dict, List, Tuple

import mpmath as mp

mp.mp.dps = 50

BASE = (
    "https://raw.githubusercontent.com/Wang-Group/"
    "Reasoning-Language-Model-as-Rule-Finder/"
    "66cee5ac0d371d78e16ff625de4d83f211c11bd0/"
)
UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}

RULES = [
    (1, 15), (3, 1), (3, 2), (7, 2), (8, 5), (10, 2), (10, 8), (11, 3),
    (12, 4), (12, 6), (14, 5), (14, 9), (19, 5), (23, 6), (24, 2), (29, 9),
    (30, 2), (32, 14), (8, 7), (10, 7), (12, 1), (19, 4),
]


def fetch(rel: str) -> bytes:
    return urllib.request.urlopen(urllib.request.Request(BASE + rel, headers=UA), timeout=25).read()


def load_csv(b: bytes) -> Tuple[List[str], List[Dict[str, str]]]:
    txt = b.decode("utf-8-sig")
    r = csv.reader(io.StringIO(txt), strict=True)
    rows = list(r)
    hdr = rows[0]
    assert len(hdr) == len(set(hdr)), f"Duplicate header: {hdr}"
    return hdr, [dict(zip(hdr, row)) for row in rows[1:]]


def exact_fisher_2s(a: int, b: int, c: int, d: int) -> Fraction:
    """Two-sided Fisher exact test (prob <= obs prob)."""
    n1, n2 = a + b, c + d
    k = a + c
    n = n1 + n2
    denom = math.comb(n, k)

    def prob(x: int) -> Fraction:
        return Fraction(math.comb(n1, x) * math.comb(n2, k - x), denom)

    p0 = prob(a)
    lo, hi = max(0, k - n2), min(n1, k)
    return sum((prob(x) for x in range(lo, hi + 1) if prob(x) <= p0), Fraction(0))


def exact_mwu_2s(xs: List[float], ys: List[float]) -> Fraction:
    """Exact two-sided Mann-Whitney U (rank-sum DP supporting arbitrary ties)."""
    n1, n2 = len(xs), len(ys)
    # Assign doubled average ranks so every rank sum is an integer!
    pooled = [(v, 0) for v in xs] + [(v, 1) for v in ys]
    pooled.sort(key=lambda t: t[0])
    ranks2: List[int] = []
    i = 0
    while i < len(pooled):
        j = i
        while j + 1 < len(pooled) and pooled[j + 1][0] == pooled[i][0]:
            j += 1
        # Average rank in 1..N is (i+1 + j+1)/2, so doubled is i + j + 2
        r2 = i + j + 2
        ranks2.extend([r2] * (j - i + 1))
        i = j + 1
    obs_r2 = sum(r2 for (_, grp), r2 in zip(pooled, ranks2) if grp == 0)
    mu_r2 = n1 * (n1 + n2 + 1)  # doubled mean rank sum
    dist = abs(obs_r2 - mu_r2)

    # DP: dp[(k, s)] = number of k-subsets with doubled-rank sum s
    dp: Dict[Tuple[int, int], int] = {(0, 0): 1}
    for r2 in ranks2:
        new_dp = dict(dp)
        for (k, s), cnt in dp.items():
            if k < n1:
                key = (k + 1, s + r2)
                new_dp[key] = new_dp.get(key, 0) + cnt
        dp = new_dp
    total = math.comb(n1 + n2, n1)
    ext = sum(cnt for (k, s), cnt in dp.items() if k == n1 and abs(s - mu_r2) >= dist)
    return Fraction(ext, total)


def welch_p(xs: List[float], ys: List[float]) -> float | None:
    if len(xs) < 2 or len(ys) < 2:
        return None
    m1, m2 = mp.mpf(sum(xs)) / len(xs), mp.mpf(sum(ys)) / len(ys)
    v1 = sum((mp.mpf(x) - m1) ** 2 for x in xs) / (len(xs) - 1)
    v2 = sum((mp.mpf(y) - m2) ** 2 for y in ys) / (len(ys) - 1)
    a, b = v1 / len(xs), v2 / len(ys)
    if a + b == 0:
        return 0.0 if m1 != m2 else 1.0
    t = abs(m1 - m2) / mp.sqrt(a + b)
    df = (a + b) ** 2 / (a**2 / (len(xs) - 1) + b**2 / (len(ys) - 1))
    return float(mp.betainc(df / 2, mp.mpf("0.5"), 0, df / (df + t**2), regularized=True))


def holm_adjust(ps: List[float]) -> List[float]:
    m = len(ps)
    order = sorted(range(m), key=lambda i: ps[i])
    adj = [0.0] * m
    run_max = 0.0
    for r, idx in enumerate(order):
        val = min(1.0, (m - r) * ps[idx])
        run_max = max(run_max, val)
        adj[idx] = run_max
    return adj


def bh_adjust(ps: List[float]) -> List[float]:
    m = len(ps)
    order = sorted(range(m), key=lambda i: ps[i], reverse=True)
    adj = [0.0] * m
    run_min = 1.0
    for r_rev, idx in enumerate(order):
        rank = m - r_rev
        val = min(1.0, ps[idx] * m / rank)
        run_min = min(run_min, val)
        adj[idx] = run_min
    return adj


def main() -> None:
    print("=== 1. ROOT PRIMARY FILES & SHA-256 ===")
    b_data = fetch("agent/data/data.csv")
    b_shap = fetch("results/rule_selection_o1/o1_rules_SHAP_value/mean_shap_values.csv")
    b_top = fetch("results/rule_selection_o1/o1_rules_SHAP_value/top_20_shap_features.txt")
    for lbl, b, pref in [
        ("data.csv", b_data, "b1713f5a"),
        ("mean_shap_values.csv", b_shap, "5585254a"),
        ("top_20_shap_features.txt", b_top, "982417aa"),
    ]:
        h = hashlib.sha256(b).hexdigest()
        assert h.startswith(pref), f"{lbl} mismatch {h}"
        print(f"  {lbl:26s} {len(b):5d} B sha256={h} [MATCH]")

    _, data_rows = load_csv(b_data)
    assert len(data_rows) == 36
    smiles_to_idx = {r["SMILES"]: i + 1 for i, r in enumerate(data_rows)}  # 1..36
    yields = {i + 1: float(r["yield"]) for i, r in enumerate(data_rows)}
    fes = {i + 1: float(r["Fe_loading"]) for i, r in enumerate(data_rows)}
    med_y = statistics.median(yields.values())
    labels = {i: (1 if yields[i] > med_y else 0) for i in range(1, 37)}
    mx_f, my_y = sum(fes.values()) / 36, sum(yields.values()) / 36
    r_fe_y = sum((fes[i] - mx_f) * (yields[i] - my_y) for i in range(1, 37)) / math.sqrt(
        sum((fes[i] - mx_f) ** 2 for i in range(1, 37)) * sum((yields[i] - my_y) ** 2 for i in range(1, 37))
    )
    print(f"  median_y={med_y:.10f} (High={sum(labels.values())}/Low={36-sum(labels.values())}), r(Fe,y)={r_fe_y:.6f}")

    # Load SHAP ranks
    _, shap_rows = load_csv(b_shap)
    shap_map = {r["Rule"]: (idx + 1, float(r["Mean_SHAP_Value"])) for idx, r in enumerate(sorted(shap_rows, key=lambda x: -float(x["Mean_SHAP_Value"])))}

    # Check exact MWU/Fisher positive control
    assert exact_fisher_2s(1, 0, 17, 18) == Fraction(1)
    assert exact_mwu_2s([1.0], [2.0, 3.0]) == Fraction(2, 3)

    print("\n=== 2. FETCH 14 FOLDS & RECONSTRUCT 22 RULE VECTORS ===")
    folds = sorted({f for f, _ in RULES})
    fold_vecs: Dict[int, Dict[str, List[int]]] = {}
    fold_test_idx: Dict[int, int] = {}
    fold_selected: Dict[int, set] = {}
    for f in folds:
        pref = f"results/LLM_pipeline_outputs/yield_o1/{f}/"
        _, tr_set = load_csv(fetch(pref + "train_set.csv"))
        _, te_set = load_csv(fetch(pref + "test_set.csv"))
        tr_hdr, tr_m = load_csv(fetch(pref + "best_train_matrix.csv"))
        te_hdr, te_m = load_csv(fetch(pref + "best_test_matrix.csv"))
        sel_hdr, _ = load_csv(fetch(pref + "best_selected_train_mtx.csv"))
        assert len(tr_set) == 35 and len(te_set) == 1 and len(tr_m) == 35 and len(te_m) == 1
        assert tr_hdr == te_hdr
        fold_selected[f] = set(sel_hdr)
        te_i = smiles_to_idx[te_set[0]["SMILES"]]
        fold_test_idx[f] = te_i
        tr_is = [smiles_to_idx[r["SMILES"]] for r in tr_set]
        assert set(tr_is).isdisjoint({te_i}) and len(set(tr_is)) == 35
        vmap: Dict[str, List[int]] = {}
        for col in tr_hdr:
            vec = [0] * 36
            for row_i, mod_i in enumerate(tr_is):
                v = int(tr_m[row_i][col])
                assert v in (-1, 0, 1)
                vec[mod_i - 1] = v
            vt = int(te_m[0][col])
            assert vt in (-1, 0, 1)
            vec[te_i - 1] = vt
            vmap[col] = vec
        fold_vecs[f] = vmap

    print(f"Loaded {len(folds)} folds cleanly.")

    print("\n=== 3. ALL 22 RULES: EXACT FISHER, EXACT MWU, WELCH, HOLM/BH ===")
    p_fish_list: List[float] = []
    p_mwu_list: List[float] = []
    p_wel_list: List[float] = []
    vecs: Dict[str, Tuple[int, ...]] = {}
    sparse = 0
    ho_zero = 0
    absent_sel: List[str] = []
    rule_records = []
    for f, rnum in RULES:
        col = f"Rule {rnum}"
        rid = f"rlmrf-{f}-{rnum}"
        vec = fold_vecs[f][col]
        vecs[rid] = tuple(vec)
        te_i = fold_test_idx[f]
        if vec[te_i - 1] == 0:
            ho_zero += 1
        if col not in fold_selected[f]:
            absent_sel.append(f"{f}-{rnum}")
        # Determine A vs B (bipolar for 30-2: +1 vs -1; unipolar otherwise)
        if rid == "rlmrf-30-2":
            idx_a = [i + 1 for i, v in enumerate(vec) if v == 1]
            idx_b = [i + 1 for i, v in enumerate(vec) if v == -1]
            hits = sum(labels[i] == 1 for i in idx_a) + sum(labels[i] == 0 for i in idx_b)
            n_in = len(idx_a) + len(idx_b)
            a_ct = sum(labels[i] == 1 for i in idx_a)
            b_ct = sum(labels[i] == 0 for i in idx_a)
            c_ct = sum(labels[i] == 1 for i in idx_b)
            d_ct = sum(labels[i] == 0 for i in idx_b)
        else:
            nz = [v for v in vec if v != 0]
            sign = nz[0]
            idx_a = [i + 1 for i, v in enumerate(vec) if v == sign]
            idx_b = [i + 1 for i, v in enumerate(vec) if v == 0]
            n_in = len(idx_a)
            hits = sum((labels[i] == 1 if sign == 1 else labels[i] == 0) for i in idx_a)
            a_ct = sum(labels[i] == 1 for i in idx_a)
            b_ct = sum(labels[i] == 0 for i in idx_a)
            c_ct = sum(labels[i] == 1 for i in idx_b)
            d_ct = sum(labels[i] == 0 for i in idx_b)
        if n_in <= 3:
            sparse += 1
        pf = exact_fisher_2s(a_ct, b_ct, c_ct, d_ct)
        xs = [yields[i] for i in idx_a]
        ys = [yields[i] for i in idx_b]
        pm = exact_mwu_2s(xs, ys)
        pw = welch_p(xs, ys)
        fe_diff = sum(fes[i] for i in idx_a) / len(idx_a) - sum(fes[i] for i in idx_b) / len(idx_b)
        p_fish_list.append(float(pf))
        p_mwu_list.append(float(pm))
        p_wel_list.append(pw if pw is not None else 1.0)
        rule_records.append((rid, n_in, hits, sum(xs)/len(xs), sum(ys)/len(ys), fe_diff, pf, pm, pw))

    hf = holm_adjust(p_fish_list)
    bf = bh_adjust(p_fish_list)
    hm = holm_adjust(p_mwu_list)
    bm = bh_adjust(p_mwu_list)
    hw = holm_adjust(p_wel_list)
    bw = bh_adjust(p_wel_list)

    for i, (rid, n_in, hits, ma, mb, fed, pf, pm, pw) in enumerate(rule_records):
        pws = f"{pw:.2e}" if pw is not None else "N/A"
        print(f"  {rid:11s} n={n_in:2d} {hits:2d}/{n_in:<2d} mA/B={ma:.3f}/{mb:.3f} Fe={fed:+.3f} F={str(pf):8s} M={str(pm) if pm.denominator<10000 else f'{float(pm):.4f}':8s} W={pws:8s} hM={hm[i]:.4f} bM={bm[i]:.4f}")

    print(f"\nSummary counts:")
    print(f"  Fisher <0.05 raw/Holm/BH = {sum(p<0.05 for p in p_fish_list)}/{sum(p<0.05 for p in hf)}/{sum(p<0.05 for p in bf)} (min raw={min(p_fish_list):.4f}, min BH={min(bf):.4f})")
    print(f"  MWU    <0.05 raw/Holm/BH = {sum(p<0.05 for p in p_mwu_list)}/{sum(p<0.05 for p in hm)}/{sum(p<0.05 for p in bm)} (min Holm={min(hm):.4f}, min BH={min(bm):.4f})")
    print(f"  Welch  <0.05 raw/Holm/BH = {sum(p<0.05 for p in p_wel_list)}/{sum(p<0.05 for p in hw)}/{sum(p<0.05 for p in bw)}")
    print(f"  sparse(n<=3)={sparse}/22, distinct_vectors={len(set(vecs.values()))}, heldout_enc_0={ho_zero}/22")
    print(f"  absent from best_selected_train_mtx ({len(absent_sel)}): {absent_sel}")
    print(f"  1-15 == 23-6: {vecs['rlmrf-1-15']==vecs['rlmrf-23-6']}, 3-1 == 7-2: {vecs['rlmrf-3-1']==vecs['rlmrf-7-2']}")

    # Opposite-sign conflicts
    conflicts = [i + 1 for i in range(36) if (1 in [v[i] for v in vecs.values()]) and (-1 in [v[i] for v in vecs.values()])]
    print(f"  opposite-sign modifiers ({len(conflicts)}/36): {conflicts}")

    # 12-6 sensitivity expansions: 5-mol (+#10,#35) and 6-mol (+#29)
    print("\n=== 4. rlmrf-12-6 SENSITIVITY EXPANSIONS ===")
    base_126 = [i + 1 for i, v in enumerate(vecs["rlmrf-12-6"]) if v == -1]
    for lbl, extra in [("5-mol (+#10,#35)", [10, 35]), ("6-mol (+#10,#29,#35)", [10, 29, 35])]:
        grp = sorted(set(base_126) | set(extra))
        oth = [i for i in range(1, 37) if i not in grp]
        hits = sum(labels[i] == 0 for i in grp)
        my = sum(yields[i] for i in grp) / len(grp)
        pf_s = exact_fisher_2s(sum(labels[i] == 1 for i in grp), hits, sum(labels[i] == 1 for i in oth), sum(labels[i] == 0 for i in oth))
        pm_s = exact_mwu_2s([yields[i] for i in grp], [yields[i] for i in oth])
        print(f"  {lbl}: grp={grp} acc={hits}/{len(grp)} mean={my:.6f} Fisher={pf_s} ({float(pf_s):.4f}) MWU={pm_s} ({float(pm_s):.4f})")

    # Key SMARTS/rule text spot checks (1-15, 23-6, 29-9, 32-14, 7-2, 3-2, 3-1, 30-2, 24-2, 10-8, 12-6, Fold 29 Rule 15)
    print("\n=== 5. DIRECT SMARTS / RULE TEXT SPOT CHECKS ===")
    checks = [
        (1, "best_rule_code.txt", "[SX2H]-c1ccccc1"),
        (23, "best_rule_code.txt", "[SX2H][C;!R][C;!R]?[C;!R]?"),
        (29, "best_rule_code.txt", "[OX2H]"),
        (32, "best_rule_code.txt", "[OX2H]"),
        (7, "best_rule_code.txt", "c1ccc(N)cc1"),
        (3, "best_rule_code.txt", "[c][CH2Br]"),
        (3, "best_rule_code.txt", "[c][C](=O)[O,H]"),
        (30, "best_rule_code.txt", "[NX3](=O)=O"),
        (24, "best_rule_code.txt", "[c][NX3H2]"),
        (10, "best_rule_code.txt", "[c][CX3H](=O)"),
        (12, "best_rule_code.txt", "[CH2][CH2][CH2][CH2][CH2][CH2]"),
        (8, "best_rule_code.txt", "[CX4]([F])([F])[F]"),
        (19, "best_rule_code.txt", "[n]"),
        (10, "best_rules.txt", "4-hydroxybenzoic acid"),
        (29, "best_rules.txt", "Rule 15"),
    ]
    cache: Dict[Tuple[int, str], str] = {}
    for f, fn, tok in checks:
        key = (f, fn)
        if key not in cache:
            cache[key] = fetch(f"results/LLM_pipeline_outputs/yield_o1/{f}/{fn}").decode("utf-8", errors="replace")
        found = tok in cache[key]
        print(f"  fold {f:2d} {fn:18s} contains {tok!r}: {found}")
        assert found, f"missing {tok} in fold {f}/{fn}"
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
