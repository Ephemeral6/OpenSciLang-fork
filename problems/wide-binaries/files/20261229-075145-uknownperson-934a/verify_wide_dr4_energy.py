"""Independent combinatorial and algebraic verification of OpenSciLang record `wide-dr4-energy`.

Uses ONLY the attached CC BY 4.0 tables (`results.csv`, `models.csv`, `edges.csv`, `effects.csv`,
`logic.csv`, `corners.csv`, `transitions.csv`, `parallax.csv`, `proxies.csv`, `subgroups.csv`,
`thresholds.csv`, `depth.csv`, `checks.csv`, `witnesses.csv`) in
`problems/wide-binaries/files/wide-dr4-energy/`.
Does NOT read or execute any author Python code. Does NOT re-query Gaia ESA Archive.

Verifies:
1. All 123 models x 4,762 pairs = 585,726 entries in `results.csv` against `models.csv`
   (Z/W/N counts, 0 undecided, EDR3 x00=35 vs DR4 x63=50, 23 both, 12 exit, 27 enter).
2. All 31 rows of `subgroups.csv`, 8 rows of `proxies.csv`, 16 rows of `corners.csv`,
   and 8 rows of `parallax.csv` directly rebuilt from `results.csv`.
3. All 192 edges in `edges.csv` (6 factors x 32 backgrounds) AND exact 720-permutation
   Shapley averages in `effects.csv` (both factorial weights AND explicit 720-order enumeration).
4. All 128 pairs with >=1 exclusion in the 64-combo lattice (`logic.csv`): minimal
   variable support, exact truth-table reconstruction of all 64 combos, 15 always-excluded,
   12 exits (10 M-only, 445339 P-only, 934046 PME), 27 entries (12 centres, 6 errors,
   3 overlap, 12 both-required: 6 PE, 4 MW, plus 1557603 and 923494=PMWEC),
   and 923494 flipping uniquely between 1.002x and 1.005x.
5. Cross-star correlation outer-enclosure bound (`[0.90, 1.859] = [1-rho, 1.30^2*(1+rho)]`),
   set inclusions N_{hi} <= N <= N_{lo} (EDR3 26..35, DR4 39..54, net [4, 28],
   guaranteed >=16 enters & >=7 exits), and 1.50x/1.60x reversal checks.
6. All 30 critical scale thresholds in `thresholds.csv`: disjointness of 12 EDR3 vs 18 DR4
   changing pairs, strict ordering hi_i < coarse_{i+1}, common-scale net range [9, 17],
   per-pair scale net range [-3, +27], A_15/A_16 brackets, and exact rational bounds
   on q_0 and q_1.
7. Depth, radial-velocity, fixed-mass, float32, diagonal, and witness-count checks
   (`depth.csv`, `witnesses.csv`, `checks.csv`, `transitions.csv`).
"""

import csv
import io
import itertools
import math
import os
import sys
import time
from collections import Counter
from fractions import Fraction

FACTORS = [
    ("sky", "A", 1),
    ("parallax", "P", 2),
    ("motion", "M", 4),
    ("sigma_p", "E", 8),
    ("sigma_mu", "W", 16),
    ("correlation", "C", 32),
]


def load_csv(base_dir, name):
    with open(os.path.join(base_dir, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    t0 = time.time()
    base_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join("problems", "wide-binaries", "files", "wide-dr4-energy")

    models = load_csv(base_dir, "models.csv")
    results = load_csv(base_dir, "results.csv")
    lbl_idx = {m["label"]: i for i, m in enumerate(models)}
    assert len(models) == 123 and len(results) == 4762

    # 1. Verify Z, W, N totals for all 123 models
    tot_Z = tot_W = tot_N = 0
    model_mismatches = 0
    for i, m in enumerate(models):
        c = Counter(r["states"][i] for r in results)
        z, w, n = c["Z"], c["W"], c["N"]
        if z + w + n != 4762 or (z, w, n) != (int(m["Z"]), int(m["W"]), int(m["N"])):
            model_mismatches += 1
        tot_Z += z; tot_W += w; tot_N += n
    print("== 1. Models & Results (123 x 4,762 = 585,726 entries) ==")
    print(f"  Totals: Z={tot_Z}, W={tot_W}, feasible(Z+W)={tot_Z+tot_W}, N={tot_N}, sum={tot_Z+tot_W+tot_N}")
    print(f"  Model mismatches vs models.csv: {model_mismatches}")

    def is_excl(r, label):
        return 1 if r["states"][lbl_idx[label]] == "N" else 0

    def trans(subset, a_lbl, b_lbl):
        old = new = both = ent = exi = nei = 0
        for r in subset:
            ea, eb = is_excl(r, a_lbl), is_excl(r, b_lbl)
            old += ea; new += eb
            if ea and eb: both += 1
            elif eb and not ea: ent += 1
            elif ea and not eb: exi += 1
            else: nei += 1
        return (len(subset), old, new, both, ent, exi, nei, new - old)

    # Check witnesses.csv count matches W + 2 depth witnesses (limit813, limit15)
    wit = load_csv(base_dir, "witnesses.csv")
    wit_main = [w for w in wit if not w["case"].startswith("limit")]
    wit_lim = [w["row1"] + ":" + w["case"] for w in wit if w["case"].startswith("limit")]
    print(f"  witnesses.csv rows: {len(wit)} (main={len(wit_main)} == tot_W={tot_W}: {len(wit_main) == tot_W}, depth={wit_lim})")

    # 2. Subgroups, proxies, corners, parallax, transitions
    print("\n== 2. Subgroups, Proxies, Corners, Parallax, Transitions ==")
    sg_ref = load_csv(base_dir, "subgroups.csv")
    def filter_sg(name):
        if name == "all": return results
        if name in ("250-500", "500-1000", "1000-1500"): return [r for r in results if r["bin_au"] == name]
        if name in ("direct", "filled", "propagated"): return [r for r in results if r["stage"] == name]
        if name == "omitted": return [r for r in results if r["stage"] != "direct"]
        if name == "strict_agis": return [r for r in results if r["strict_agis"] == "1"]
        if name == "not_strict_agis": return [r for r in results if r["strict_agis"] == "0"]
        if name == "used_nss": return [r for r in results if r["used_nss"] == "1"]
        if name == "not_used_nss": return [r for r in results if r["used_nss"] == "0"]
        if name == "trajectory": return [r for r in results if r["trajectory"] == "1"]
        if name == "not_trajectory": return [r for r in results if r["trajectory"] == "0"]
        if name == "changed_id": return [r for r in results if r["changed_id"] == "1"]
        if name == "not_changed_id": return [r for r in results if r["changed_id"] == "0"]
        if name == "contract": return [r for r in results if r["contract"] == "1"]
        if name == "not_contract": return [r for r in results if r["contract"] == "0"]
        if name == "e_fast": return [r for r in results if r["e_fast"] == "1"]
        if name == "not_e_fast": return [r for r in results if r["e_fast"] == "0"]
        if name == "a_fast": return [r for r in results if r["a_fast"] == "1"]
        if name == "not_a_fast": return [r for r in results if r["a_fast"] == "0"]
        if name == "e_gap5": return [r for r in results if r["e_gap5"] == "1"]
        if name == "not_e_gap5": return [r for r in results if r["e_gap5"] == "0"]
        if name == "a_gap5": return [r for r in results if r["a_gap5"] == "1"]
        if name == "not_a_gap5": return [r for r in results if r["a_gap5"] == "0"]
        if name == "fast_00": return [r for r in results if r["e_fast"] == "0" and r["a_fast"] == "0"]
        if name == "fast_01": return [r for r in results if r["e_fast"] == "0" and r["a_fast"] == "1"]
        if name == "fast_10": return [r for r in results if r["e_fast"] == "1" and r["a_fast"] == "0"]
        if name == "fast_11": return [r for r in results if r["e_fast"] == "1" and r["a_fast"] == "1"]
        if name == "new_p_both_gap5": return [r for r in results if r["gap5_grid"][1] == "1" and r["gap5_grid"][3] == "1"]
        raise ValueError(name)
    sg_bad = 0
    for s in sg_ref:
        got = trans(filter_sg(s["group"]), "x00", "x63")
        exp = tuple(int(s[k]) for k in ("n", "old", "new", "both", "enter", "exit", "neither", "net"))
        if got != exp: sg_bad += 1
    print(f"  subgroups.csv ({len(sg_ref)} rows): mismatches={sg_bad}")

    pr_ref = load_csv(base_dir, "proxies.csv")
    pr_bad = 0
    for p in pr_ref:
        v = p["version"]
        fk, gk, lbl = ("e_fast", "e_gap5", "x00") if v == "e" else ("a_fast", "a_gap5", "x63")
        sub = [r for r in results if r[fk] == p["fast"] and r[gk] == p["gap"]]
        ex = sum(is_excl(r, lbl) for r in sub)
        if (len(sub), ex, len(sub) - ex) != (int(p["n"]), int(p["excluded"]), int(p["feasible"])):
            pr_bad += 1
    print(f"  proxies.csv ({len(pr_ref)} rows): mismatches={pr_bad}")

    co_ref = load_csv(base_dir, "corners.csv")
    co_bad = 0
    for c in co_ref:
        tup = tuple(int(c[k]) for k in ("old", "centres_only", "errors_only", "new"))
        sub = [r for r in results if (is_excl(r, "x00"), is_excl(r, "x07"), is_excl(r, "x56"), is_excl(r, "x63")) == tup]
        con = sum(int(r["contract"]) for r in sub)
        # only_old_p_new_error_gap: gap5_grid order is (old_p_old_e, new_p_old_e, old_p_new_e, new_p_new_e)
        og = sum(1 for r in sub if r["gap5_grid"] == "0010")
        if (len(sub), con, og) != (int(c["n"]), int(c["contract"]), int(c["only_old_p_new_error_gap"])):
            co_bad += 1
    # Difference-in-differences
    h0 = sum(is_excl(r, "x00") for r in results)
    h7 = sum(is_excl(r, "x07") for r in results)
    h56 = sum(is_excl(r, "x56") for r in results)
    h63 = sum(is_excl(r, "x63") for r in results)
    print(f"  corners.csv ({len(co_ref)} rows): mismatches={co_bad}, H(0,7,56,63)=({h0},{h7},{h56},{h63}), DiD={h63-h7-h56+h0}")

    pa_ref = load_csv(base_dir, "parallax.csv")
    pa_bad = 0
    for pa in pa_ref:
        gi = int(pa["contrast"]) + 2 * int(pa["sigma_p"])
        lbl = pa["case"]
        lg = sum(1 for r in results if r["gap5_grid"][gi] == "1")
        ex = sum(is_excl(r, lbl) for r in results)
        bt = sum(1 for r in results if r["gap5_grid"][gi] == "1" and is_excl(r, lbl))
        if (lg, ex, bt, ex - bt) != (int(pa["large_gap"]), int(pa["excluded"]), int(pa["both"]), int(pa["excluded_small_gap"])):
            pa_bad += 1
    print(f"  parallax.csv ({len(pa_ref)} rows): mismatches={pa_bad}")

    tr_ref = load_csv(base_dir, "transitions.csv")
    tr_bad = 0
    for t in tr_ref:
        got = trans(filter_sg(t["group"]), t["before"], t["after"])
        exp = tuple(int(t[k]) for k in ("n", "old", "new", "both", "enter", "exit", "neither", "net"))
        if got != exp: tr_bad += 1
    print(f"  transitions.csv ({len(tr_ref)} rows): mismatches={tr_bad}")

    # 3. All 192 edges & exact 720-permutation Shapley effects
    print("\n== 3. All 192 edges & exact 720-permutation Shapley effects ==")
    ed_ref = load_csv(base_dir, "edges.csv")
    ed_map = {(e["factor"], int(e["before"]), int(e["after"])): e for e in ed_ref}
    assert len(ed_ref) == 192
    ed_bad = 0
    edge_stats = {}
    for fi, (fname, fcode, fbit) in enumerate(FACTORS):
        other_bits = [b for _, _, b in FACTORS if b != fbit]
        for submask in range(32):
            bef = sum(other_bits[j] for j in range(5) if (submask >> j) & 1)
            aft = bef | fbit
            k = bin(bef).count("1")
            paths = math.factorial(k) * math.factorial(5 - k)
            got = trans(results, f"x{bef:02d}", f"x{aft:02d}")
            edge_stats[(fname, bef, aft)] = (paths, got)
            ref = ed_map[(fname, bef, aft)]
            exp = tuple(int(ref[kk]) for kk in ("n", "old", "new", "both", "enter", "exit", "neither", "net"))
            if paths != int(ref["paths"]) or got != exp:
                ed_bad += 1
    print(f"  edges.csv (192 edges): mismatches={ed_bad}")

    # Explicit 720-permutation brute-force Shapley verification!
    ef_ref = {e["factor"]: e for e in load_csv(base_dir, "effects.csv")}
    shap = {fn: [0, 0, 0, 10**9, -10**9, 10**9, -10**9, 10**9, -10**9] for fn, _, _ in FACTORS}
    for perm in itertools.permutations(range(6)):
        mask = 0
        for idx in perm:
            fn, _, fbit = FACTORS[idx]
            nxt = mask | fbit
            _, got = edge_stats[(fn, mask, nxt)]
            ent, exi, net = got[4], got[5], got[7]
            s = shap[fn]
            s[0] += ent; s[1] += exi; s[2] += net
            s[3] = min(s[3], ent); s[4] = max(s[4], ent)
            s[5] = min(s[5], exi); s[6] = max(s[6], exi)
            s[7] = min(s[7], net); s[8] = max(s[8], net)
            mask = nxt
    ef_bad = 0
    total_net_sum = 0
    for fn, fc, _ in FACTORS:
        s = shap[fn]
        ref = ef_ref[fn]
        total_net_sum += s[2]
        if (s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7], s[8]) != (
            int(ref["enter_sum"]), int(ref["exit_sum"]), int(ref["net_sum"]),
            int(ref["enter_min"]), int(ref["enter_max"]),
            int(ref["exit_min"]), int(ref["exit_max"]),
            int(ref["net_min"]), int(ref["net_max"]),
        ):
            ef_bad += 1
        print(f"  {fn:12s} ({fc}): net in [{s[7]:+3d}, {s[8]:+3d}], mean={s[2]/720:+.7f}")
    print(f"  effects.csv mismatches={ef_bad}, sum of mean nets = {total_net_sum/720:.1f}")

    # 4. Logic truth table (128 pairs)
    print("\n== 4. Logic truth table (logic.csv, 128 pairs) ==")
    lg_ref = load_csv(base_dir, "logic.csv")
    lg_map = {int(r["row1"]): r for r in lg_ref}
    idx64 = [lbl_idx[f"x{b:02d}"] for b in range(64)]
    lg_bad = 0
    n_ever = 0
    n_always = 0
    exits_vars = Counter()
    entries_vars = Counter()
    r923494_info = None
    for r in results:
        vals = [1 if r["states"][idx64[b]] == "N" else 0 for b in range(64)]
        ne = sum(vals)
        if ne == 0:
            continue
        n_ever += 1
        if ne == 64:
            n_always += 1
        # Active factors
        active = []
        for fn, fc, fbit in FACTORS:
            if any(vals[b] != vals[b | fbit] for b in range(64) if not (b & fbit)):
                active.append((fc, fbit))
        vstr = "".join(fc for fc, _ in active)
        # Build compressed truth table
        k = len(active)
        tt = []
        for cm in range(1 << k):
            b = 0
            for j, (_, fbit) in enumerate(active):
                if (cm >> j) & 1:
                    b |= fbit
            tt.append(str(vals[b]))
        tstr = "".join(tt)
        # Verify full 64-combo reconstruction!
        for b in range(64):
            cm = 0
            for j, (_, fbit) in enumerate(active):
                if b & fbit:
                    cm |= (1 << j)
            assert int(tstr[cm]) == vals[b]
        row1 = int(r["row1"])
        ref = lg_map[row1]
        if ref["variables"] != vstr or ref["truth"] != tstr or int(ref["n_excluded"]) != ne:
            lg_bad += 1
        if vals[0] == 1 and vals[63] == 0:
            exits_vars[f"{row1}:{vstr}" if vstr != "M" else "M"] += 1
        if vals[0] == 0 and vals[63] == 1:
            if vals[7] == 0 and vals[56] == 0:
                entries_vars[vstr] += 1
        if row1 == 923494:
            r923494_info = (vstr, tstr, is_excl(r, "a_f1002"), is_excl(r, "a_f1005"), is_excl(r, "a_diagonal"))
    # Verify unique flipper between 1.002x and 1.005x
    flip_1002_1005 = [int(r["row1"]) for r in results if is_excl(r, "a_f1002") != is_excl(r, "a_f1005")]
    flip_1000_1002 = [int(r["row1"]) for r in results if is_excl(r, "x63") != is_excl(r, "a_f1002")]
    print(f"  ever_excl={n_ever}, always_excl={n_always}, logic.csv mismatches={lg_bad}")
    print(f"  12 exits breakdown: {dict(exits_vars)}")
    print(f"  12 both-required entries: {dict(entries_vars)}")
    print(f"  row 923494: vars={r923494_info[0]}, a_f1002={r923494_info[2]}, a_f1005={r923494_info[3]}, a_diagonal={r923494_info[4]}")
    print(f"  flips 1.000->1.002: {flip_1000_1002}, flips 1.002->1.005: {flip_1002_1005}")

    # 5. Cross-star correlation outer-enclosure bound ([0.90, 1.859])
    print("\n== 5. Cross-star correlation outer-enclosure bound ==")
    rho = Fraction(1, 10)
    h_max = Fraction(13, 10)
    lo_fac = 1 - rho
    hi_fac = (h_max ** 2) * (1 + rho)
    print(f"  rho={rho}, h_max={h_max} => lo_fac={lo_fac} ({float(lo_fac)}), hi_fac={hi_fac} ({float(hi_fac)})")
    e_lo = {int(r["row1"]) for r in results if is_excl(r, "e_lo")}
    e_hi = {int(r["row1"]) for r in results if is_excl(r, "e_hi")}
    e_0  = {int(r["row1"]) for r in results if is_excl(r, "x00")}
    a_lo = {int(r["row1"]) for r in results if is_excl(r, "a_lo")}
    a_hi = {int(r["row1"]) for r in results if is_excl(r, "a_hi")}
    a_0  = {int(r["row1"]) for r in results if is_excl(r, "x63")}
    assert e_hi <= e_0 <= e_lo and a_hi <= a_0 <= a_lo
    guar_enter = len(a_hi - e_lo)
    guar_exit = len(e_hi - a_lo)
    print(f"  EDR3 [hi, lo]=[{len(e_hi)}, {len(e_lo)}], DR4 [hi, lo]=[{len(a_hi)}, {len(a_lo)}]")
    print(f"  Net range=[{len(a_hi)-len(e_lo)}, {len(a_lo)-len(e_hi)}], guar_enter={guar_enter}, guar_exit={guar_exit}")
    # Check reversal at 1.50x / 1.60x
    for lbl in ("e_f150", "e_f160", "a_f150", "a_f160"):
        cnt = sum(is_excl(r, lbl) for r in results)
        print(f"  {lbl}: N={cnt}")

    # 6. All 30 critical scale thresholds (thresholds.csv)
    print("\n== 6. All 30 critical scale thresholds (thresholds.csv) ==")
    th = load_csv(base_dir, "thresholds.csv")
    assert len(th) == 30
    e_chg_res = {int(r["row1"]) for r in results if is_excl(r, "x00") != is_excl(r, "e_f160")}
    a_chg_res = {int(r["row1"]) for r in results if is_excl(r, "x63") != is_excl(r, "a_f160")}
    e_chg_th = {int(t["row1"]) for t in th if t["release"] == "EDR3"}
    a_chg_th = {int(t["row1"]) for t in th if t["release"] == "AGIS"}
    assert e_chg_res == e_chg_th and a_chg_res == a_chg_th
    assert e_chg_th.isdisjoint(a_chg_th)
    ord_ok = True
    cur_diff = 15
    min_d = max_d = cur_diff
    A_list = []
    E_list = []
    for i, t in enumerate(th):
        c, l, u = int(t["coarse"]), int(t["lo"]), int(t["hi"])
        if not (c <= l <= u and u - l == 2):
            ord_ok = False
        if i > 0 and not (int(th[i - 1]["hi"]) < c):
            ord_ok = False
        if t["release"] == "AGIS":
            cur_diff -= 1
            A_list.append((l, u))
        else:
            cur_diff += 1
            E_list.append((l, u))
        min_d = min(min_d, cur_diff)
        max_d = max(max_d, cur_diff)
    print(f"  EDR3 changing={len(e_chg_th)}, AGIS changing={len(a_chg_th)}, disjoint=True, strict_order={ord_ok}")
    print(f"  Common-scale net range: [{min_d}, {max_d}]")
    print(f"  Per-pair scale net range: [{len(a_0)-len(a_chg_th)-len(e_0)}, {len(a_0)-(len(e_0)-len(e_chg_th))}]")
    print(f"  A_15=[{A_list[14][0]/1e6:.6f}, {A_list[14][1]/1e6:.6f}), A_16=[{A_list[15][0]/1e6:.6f}, {A_list[15][1]/1e6:.6f})")
    q0_lo = min(Fraction(A_list[14 + i][0], E_list[i][1]) for i in range(4))
    q0_hi = min(Fraction(A_list[14 + i][1], E_list[i][0]) for i in range(4))
    q1_lo = min(Fraction(A_list[15 + i][0], E_list[i][1]) for i in range(3))
    q1_hi = min(Fraction(A_list[15 + i][1], E_list[i][0]) for i in range(3))
    print(f"  q_0 in ({float(q0_lo):.6f}, {float(q0_hi):.6f}), q_1 in ({float(q1_lo):.6f}, {float(q1_hi):.6f})")

    # 7. Depth, RV, fixed-mass, float32
    print("\n== 7. Depth, RV-free, fixed-mass, float32, main R/lambda grid ==")
    dp = load_csv(base_dir, "depth.csv")
    depth_needed_a = sorted(int(r["row1"]) for r in results if is_excl(r, "a_same") and not is_excl(r, "x63"))
    depth_needed_e = sorted(int(r["row1"]) for r in results if is_excl(r, "e_same") and not is_excl(r, "x00"))
    print(f"  EDR3 depth-needed: {depth_needed_e}; DR4 depth-needed: {depth_needed_a} (depth.csv: {[int(d['row1']) for d in dp]})")
    fixed_diff_e = sum(is_excl(r, "e_fixed") != is_excl(r, "x00") for r in results)
    fixed_diff_a = sum(is_excl(r, "a_fixed") != is_excl(r, "x63") for r in results)
    f32_diff_a = sum(is_excl(r, "a_float32") != is_excl(r, "x63") for r in results)
    print(f"  fixed-mass diffs: EDR3={fixed_diff_e}, DR4={fixed_diff_a}; a_float32 vs x63 diffs={f32_diff_a}")
    print(f"  RV-free: EDR3={sum(is_excl(r,'e_free') for r in results)}, DR4={sum(is_excl(r,'a_free') for r in results)}")
    grid_nets = []
    for e_l, a_l in [("e_r3","a_r3"),("e_r3plus","a_r3plus"),("e_r5","a_r5"),("x00","x63"),("e_r8","a_r8"),("e_r8plus","a_r8plus")]:
        ne = sum(is_excl(r, e_l) for r in results)
        na = sum(is_excl(r, a_l) for r in results)
        grid_nets.append(na - ne)
        print(f"  {e_l:8s}->{a_l:8s}: {ne:3d} -> {na:3d} (net {na-ne:+d})")
    print(f"  6-grid net range: [{min(grid_nets)}, {max(grid_nets)}]")

    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    class Tee:
        def __init__(self, orig, buf):
            self.orig, self.buf = orig, buf
        def write(self, s):
            self.buf.write(s)
            self.orig.write(s)
            self.orig.flush()
        def flush(self):
            self.orig.flush()

    buf = io.StringIO()
    old_stdout = sys.stdout
    if hasattr(old_stdout, "reconfigure"):
        old_stdout.reconfigure(encoding="utf-8", errors="replace")
    try:
        sys.stdout = Tee(old_stdout, buf)
        main()
    finally:
        sys.stdout = old_stdout
    out_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output.txt")
    with open(out_file, "w", encoding="utf-8", newline="\n") as fout:
        fout.write(buf.getvalue())
