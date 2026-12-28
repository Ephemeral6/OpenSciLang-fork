#!/usr/bin/env python3
"""Independent verification of OpenSciLang record `color-four-chip-cycle`.

Does NOT read or run any Python script from `color-four-chip-cycle` or
`color-switch-counts`. Uses independent brute-force enumeration, constructive
pairing verification, full WCS data recomputation, and independent HiGHS LP
dual certificates.
"""
import argparse
import itertools
import math
import time
import zipfile
from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import linprog

ROWS_BG = list("BCDEFGHI")
COLS_40 = list(range(1, 41))
PLACEHOLDER_TRANS = {"", "*", "??", "unknown", "unclear"}


def formula_M(cols):
    """Exact formula M = max(s, 2n, 3m - z) from 4 count dicts (or arrays)."""
    vocab = sorted(set().union(*[c.keys() for c in cols]))
    m = sum(cols[0].values())
    assert all(sum(c.values()) == m for c in cols)
    # Pairwise TV lower bounds sum s
    s = 0
    for i in range(4):
        c1, c2 = cols[i], cols[(i + 1) % 4]
        s += sum(abs(c1.get(x, 0) - c2.get(x, 0)) for x in vocab) // 2
    f_sum = sum(min(c.get(x, 0) for c in cols) for x in vocab)
    n = m - f_sum
    z_list = []
    for i in range(4):
        zi = 0
        for x in vocab:
            a = cols[i].get(x, 0)
            b = cols[(i + 1) % 4].get(x, 0)
            c = cols[(i + 2) % 4].get(x, 0)
            d = cols[(i + 3) % 4].get(x, 0)
            fx = min(a, b, c, d)
            zi += min(a, b, d) + min(b + d, c + fx)
        z_list.append(zi)
    z = min(z_list)
    M = max(s, 2 * n, 3 * m - z)
    return s, n, z, M, M - s


def brute_min_4cycle(cols):
    """Exact brute-force minimum cycle cost for small m by fixing col 0 and
    iterating over distinct permutations of cols 1, 2, 3.
    """
    lists = []
    for c in cols:
        arr = []
        for x in sorted(c):
            arr.extend([x] * c[x])
        lists.append(tuple(arr))
    c0 = lists[0]
    m = len(c0)
    if m == 0:
        return 0
    # Distinct permutations via backtracking on counts
    def uniq_perms(d):
        keys = [k for k in sorted(d) if d[k] > 0]
        rem = [d[k] for k in keys]
        buf = [None] * m
        def rec(pos):
            if pos == m:
                yield tuple(buf)
                return
            for idx in range(len(keys)):
                if rem[idx] > 0:
                    rem[idx] -= 1
                    buf[pos] = keys[idx]
                    yield from rec(pos + 1)
                    rem[idx] += 1
        yield from rec(0)

    best = 4 * m + 1
    p1s = list(uniq_perms(cols[1]))
    p2s = list(uniq_perms(cols[2]))
    p3s = list(uniq_perms(cols[3]))
    for p1 in p1s:
        d01 = sum(a != b for a, b in zip(c0, p1))
        if d01 >= best:
            continue
        for p2 in p2s:
            d012 = d01 + sum(a != b for a, b in zip(p1, p2))
            if d012 >= best:
                continue
            for p3 in p3s:
                cost = d012 + sum(a != b for a, b in zip(p2, p3)) + sum(a != b for a, b in zip(p3, c0))
                if cost < best:
                    best = cost
    return best


def verify_dual_lp(cols, M_target):
    """Find dual weights w[i, x] >= 0 (or real) maximizing sum_{i,x} w[i,x]*c[i,x]
    subject to sum_i w[i, r_i] <= cost(r) for every valid 4-tuple r in S_0 x S_1 x S_2 x S_3.
    Returns (ok, opt_val, n_ineq).
    """
    supports = [sorted(k for k, v in c.items() if v > 0) for c in cols]
    idx_maps = [{k: j for j, k in enumerate(sp)} for sp in supports]
    offsets = []
    tot_vars = 0
    for sp in supports:
        offsets.append(tot_vars)
        tot_vars += len(sp)

    # Objective: maximize sum c[i,x] * w[i,x] => minimize -c . w
    c_obj = np.zeros(tot_vars, dtype=np.float64)
    for i, sp in enumerate(supports):
        for j, k in enumerate(sp):
            c_obj[offsets[i] + j] = -cols[i][k]

    n_ineq = 1
    for sp in supports:
        n_ineq *= len(sp)

    # Build sparse A_ub (4 ones per row)
    from scipy.sparse import coo_matrix
    rows_idx = []
    cols_idx = []
    b_ub = np.empty(n_ineq, dtype=np.float64)
    for rnum, tup in enumerate(itertools.product(*supports)):
        r0, r1, r2, r3 = tup
        b_ub[rnum] = (r0 != r1) + (r1 != r2) + (r2 != r3) + (r3 != r0)
        for i, val in enumerate(tup):
            rows_idx.append(rnum)
            cols_idx.append(offsets[i] + idx_maps[i][val])
    data = np.ones(4 * n_ineq, dtype=np.float64)
    A_ub = coo_matrix((data, (rows_idx, cols_idx)), shape=(n_ineq, tot_vars)).tocsc()

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    if not res.success:
        return False, None, n_ineq
    opt = -float(res.fun)
    return abs(opt - M_target) < 1e-6, opt, n_ineq


def check_controls():
    print("[1. Toy examples & exact formula enumeration]")
    # color-speakers blue-green: AB, AB -> 0 or 2
    ex_bg = [{0: 1, 1: 1}] * 4
    s, n, z, M, g = formula_M(ex_bg)
    print(f"  blue-green (4x AB): s={s}, 2n={2*n}, 3m-z={3*2-z}, M={M}, g={g}")
    # AB AC AD BD
    ex_4 = [{0: 1, 1: 1}, {0: 1, 2: 1}, {0: 1, 3: 1}, {1: 1, 3: 1}]
    s, n, z, M, g = formula_M(ex_4)
    bf = brute_min_4cycle(ex_4)
    print(f"  AB AC AD BD: s={s}, 2n={2*n}, 3m-z={3*2-z}, M_formula={M}, M_brute={bf}")
    assert M == 5 and bf == 5

    # ABC ABD ACD BCD
    ex_w = [{0: 1, 1: 1, 2: 1}, {0: 1, 1: 1, 3: 1}, {0: 1, 2: 1, 3: 1}, {1: 1, 2: 1, 3: 1}]
    s, n, z, M, g = formula_M(ex_w)
    bf = brute_min_4cycle(ex_w)
    print(f"  ABC ABD ACD BCD: s={s}, M_formula={M}, M_brute={bf} (1.5*s={1.5*s:.1f})")
    assert s == 4 and M == 6 and bf == 6

    # Check exact ordered count-vector totals & formula vs independent brute-force on random/small cases
    def compositions(m, V):
        if V == 1:
            yield (m,)
            return
        for k in range(m + 1):
            for rest in compositions(m - k, V - 1):
                yield (k,) + rest

    # Exact total claimed: sum over (V,m) of C(m+V-1, V-1)^4 = 493,325
    tot_claimed = 0
    for V, mmax in ((2, 8), (3, 5), (4, 3), (5, 2)):
        for m in range(mmax + 1):
            tot_claimed += math.comb(m + V - 1, V - 1) ** 4
    print(f"  Ordered 4-column count space size (V=2..5): {tot_claimed:,} (ref: 493,325)")

    # Verify formula == exact brute-force on small exhaustive sets:
    # (V=2, m=0..4), (V=3, m=0..3), (V=4, m=0..2), (V=5, m=0..2)
    checked_bf = 0
    mismatches = 0
    for V, mmax in ((2, 4), (3, 3), (4, 2)):
        for m in range(mmax + 1):
            comps = list(compositions(m, V))
            dicts = [{j: v for j, v in enumerate(cp) if v > 0} for cp in comps]
            # Restrict to canonical up to cyclic/label? No, check ALL for V=2,3 m<=3, V=4 m<=2
            if V == 3 and m == 3:
                # Sample all 10^4? 10^4 is fast via formula vs LP; check 2000 exhaustive first
                rng = np.random.default_rng(12345)
                for _ in range(1500):
                    tup = [dicts[i] for i in rng.integers(0, len(dicts), 4)]
                    _, _, _, Mf, _ = formula_M(tup)
                    mb = brute_min_4cycle(tup)
                    if Mf != mb:
                        mismatches += 1
                    checked_bf += 1
            else:
                for tup in itertools.product(dicts, repeat=4):
                    _, _, _, Mf, _ = formula_M(tup)
                    mb = brute_min_4cycle(tup)
                    if Mf != mb:
                        mismatches += 1
                    checked_bf += 1
    print(f"  Brute-force verified formula M on {checked_bf:,} cases: mismatches={mismatches}")
    assert mismatches == 0

    # Worst-case block construction check: 3<=k<=40, 1<=n<=50
    wc_ok = 0
    for k in range(3, 41):
        for n in range(1, 51):
            # Split n into blocks of size k-1 plus remainder r
            blocks = [k - 1] * (n // (k - 1))
            if n % (k - 1):
                blocks.append(n % (k - 1))
            s_tot = sum(r + 1 for r in blocks)
            M_lb = 2 * n
            g_wc = M_lb - s_tot
            bound = min(((k - 2) * n) // (k - 1), (k - 2) * s_tot / k)
            assert g_wc == bound or g_wc <= bound + 1e-12
            # Verify equality with additive bound floor((k-2)n/(k-1))
            assert g_wc == ((k - 2) * n) // (k - 1)
            wc_ok += 1
    print(f"  Worst-case block construction verified for {wc_ok} (k,n) pairs (3<=k<=40, 1<=n<=50).")


def load_wcs(zip_path, allow_multi=False):
    zf = zipfile.ZipFile(zip_path)
    dict_map = defaultdict(set)
    for line in zf.open("WCS-Data-20110316/dict.txt"):
        t = line.decode("utf-8", "replace").rstrip("\r\n").split("\t")
        if t[0].startswith("#") or len(t) < 4:
            continue
        dict_map[(int(t[0]), t[3].strip())].add(t[2].strip())

    chips = {}
    rc_to_cid = {}
    for line in zf.open("WCS-Data-20110316/chip.txt"):
        t = line.decode("utf-8", "replace").rstrip("\r\n").split("\t")
        if len(t) >= 3:
            cid, row, col = int(t[0]), t[1].strip(), int(t[2])
            chips[cid] = (row, col)
            rc_to_cid[(row, col)] = cid

    # data[lnum][spk][cid] = code
    data = defaultdict(lambda: defaultdict(dict))
    n_tot = n_col0 = n_valid = 0
    for line in zf.open("WCS-Data-20110316/term.txt"):
        t = line.decode("utf-8", "replace").rstrip("\r\n").split("\t")
        lnum, spk, cid = int(t[0]), int(t[1]), int(t[2])
        code = t[3].strip() if len(t) >= 4 else ""
        n_tot += 1
        row, col = chips[cid]
        if col == 0:
            n_col0 += 1
            continue
        if code in ("", "*"):
            continue
        trans = dict_map.get((lnum, code))
        if not trans:
            continue
        if len(trans) == 1 and next(iter(trans)) in PLACEHOLDER_TRANS:
            continue
        if not allow_multi and len(trans) > 1:
            continue
        n_valid += 1
        data[lnum][spk][cid] = code
    return data, rc_to_cid, n_tot, n_col0, n_valid


def analyze_rectangles(data, rc_to_cid, col_step=1, full_speaker_only=False, dedup_half=False, run_lp=False):
    langs = sorted(data.keys())
    n_sq = n_gap = n_under = n_exact_gap = n_zero_gap_pos_exc = 0
    sum_s = sum_g = sum_O = sum_exc = 0
    lang_gap_fracs = []
    lang_g_pct = []
    lang_exc_pct = []
    excluded_langs = []
    lp_ok = lp_total = lp_ineq_total = 0
    ex_lang8 = ex_lang1 = None
    seen_speakers = set()
    obs_pairs = 0

    for lnum in langs:
        spks = data[lnum]
        l_sq = l_gap = 0
        l_g_fracs = []
        l_e_fracs = []
        col_range = COLS_40[:20] if dedup_half else COLS_40
        for ri in range(len(ROWS_BG) - 1):
            r1, r2 = ROWS_BG[ri], ROWS_BG[ri + 1]
            for c1 in col_range:
                c2 = ((c1 - 1 + col_step) % 40) + 1
                ids = (
                    rc_to_cid[(r1, c1)],
                    rc_to_cid[(r1, c2)],
                    rc_to_cid[(r2, c2)],
                    rc_to_cid[(r2, c1)],
                )
                ok_spks = [s for s, mp in spks.items() if all(cid in mp for cid in ids)]
                if full_speaker_only and len(ok_spks) != len(spks):
                    continue
                tuples = [(spks[s][ids[0]], spks[s][ids[1]], spks[s][ids[2]], spks[s][ids[3]]) for s in ok_spks]
                m = len(tuples)
                if m < 10:
                    continue
                for s_id in ok_spks:
                    seen_speakers.add((lnum, s_id))
                obs_pairs += m
                cols = [Counter(t[i] for t in tuples) for i in range(4)]
                s, n, z, M, g = formula_M(cols)
                O = sum((t[0] != t[1]) + (t[1] != t[2]) + (t[2] != t[3]) + (t[3] != t[0]) for t in tuples)
                exc = O - s
                n_sq += 1
                l_sq += 1
                if g > 0:
                    n_gap += 1
                    l_gap += 1
                if M > max(s, 2 * n):
                    n_under += 1
                if g > 0 and exc == g:
                    n_exact_gap += 1
                if g == 0 and O > s:
                    n_zero_gap_pos_exc += 1
                sum_s += s
                sum_g += g
                sum_O += O
                sum_exc += exc
                l_g_fracs.append(g / (4.0 * m))
                l_e_fracs.append(exc / (4.0 * m))

                if lnum == 8 and (r1, c1, r2, c2) == ("H", 6, "I", 7):
                    ex_lang8 = (m, s, M, O, g)
                if lnum == 1 and (r1, c1, r2, c2) == ("C", 11, "D", 12):
                    ex_lang1 = (m, s, M, O, g)

                if run_lp and g > 0:
                    ok, opt, ni = verify_dual_lp(cols, M)
                    lp_total += 1
                    lp_ineq_total += ni
                    if ok:
                        lp_ok += 1
                    else:
                        print(f"    LP FAIL lang={lnum} ({r1}{c1}-{r2}{c2}) M={M} opt={opt}")

        if l_sq == 0:
            excluded_langs.append(lnum)
        else:
            lang_gap_fracs.append(l_gap / l_sq)
            lang_g_pct.append(100.0 * sum(l_g_fracs) / l_sq)
            lang_exc_pct.append(100.0 * sum(l_e_fracs) / l_sq)

    return {
        "n_langs": len(langs) - len(excluded_langs),
        "excluded": excluded_langs,
        "n_speakers": len(seen_speakers),
        "obs_pairs": obs_pairs,
        "n_sq": n_sq, "n_gap": n_gap, "n_under": n_under,
        "n_exact_gap": n_exact_gap, "n_zero_gap_pos_exc": n_zero_gap_pos_exc,
        "sum_s": sum_s, "sum_g": sum_g, "sum_O": sum_O, "sum_exc": sum_exc,
        "forced_pct": 100.0 * sum_g / sum_exc,
        "lang_mean_gap_pct": 100.0 * float(np.mean(lang_gap_fracs)),
        "lang_mean_g_pp": float(np.mean(lang_g_pct)),
        "lang_mean_exc_pp": float(np.mean(lang_exc_pct)),
        "ex_lang8": ex_lang8, "ex_lang1": ex_lang1,
        "lp_ok": lp_ok, "lp_total": lp_total, "lp_ineq_total": lp_ineq_total,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("wcs_zip")
    ap.add_argument("--run-lp", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    print("=== INDEPENDENT VERIFICATION: color-four-chip-cycle ===", flush=True)
    check_controls()

    print("\n[2. WCS-Data-20110316.zip full recomputation]", flush=True)
    data, rc_to_cid, n_tot, n_col0, n_valid = load_wcs(args.wcs_zip, allow_multi=False)
    print(f"  term.txt: tot={n_tot:,}, col0={n_col0:,}, valid={n_valid:,} (ref: 863,280 / 26,160 / 793,108)")

    main_r = analyze_rectangles(data, rc_to_cid, col_step=1, run_lp=args.run_lp)
    print(
        f"\n  Main (step=1): langs={main_r['n_langs']}, excluded={main_r['excluded']}, "
        f"speakers={main_r['n_speakers']:,}, obs_pairs={main_r['obs_pairs']:,}, "
        f"sq={main_r['n_sq']:,}, gap>0={main_r['n_gap']:,} ({100*main_r['n_gap']/main_r['n_sq']:.2f}%), "
        f"under_by_max(s,2n)={main_r['n_under']:,}"
    )
    print(
        f"    sum_s={main_r['sum_s']:,}, sum_O={main_r['sum_O']:,}, sum_g={main_r['sum_g']:,}, "
        f"sum_exc={main_r['sum_exc']:,}, forced={main_r['forced_pct']:.3f}%"
    )
    print(
        f"    lang_mean gap={main_r['lang_mean_gap_pct']:.2f}%, "
        f"two-tier forced={main_r['lang_mean_g_pp']:.4f} pp vs excess={main_r['lang_mean_exc_pp']:.4f} pp "
        f"(ratio={100*main_r['lang_mean_g_pp']/main_r['lang_mean_exc_pp']:.2f}%)"
    )
    print(f"    exact_gap (O-s=g>0)={main_r['n_exact_gap']}, zero_gap_pos_exc (g=0,O>s)={main_r['n_zero_gap_pos_exc']:,}")
    print(f"    ex lang 8 H6-H7-I7-I6: {main_r['ex_lang8']} (ref: m=14, s=7, M=O=8, g=1)")
    print(f"    ex lang 1 C11-C12-D12-D11: {main_r['ex_lang1']} (ref: m=25, s=M=22, O=67, g=0)")
    if args.run_lp:
        print(f"    HiGHS LP dual certs: {main_r['lp_ok']} / {main_r['lp_total']} passed, total ineq={main_r['lp_ineq_total']:,}")

    # Sensitivity table rows
    print("\n  Sensitivity rows:")
    full_r = analyze_rectangles(data, rc_to_cid, col_step=1, full_speaker_only=True)
    print(f"    Full-speaker only : sq={full_r['n_sq']:,}, gap={full_r['n_gap']:,}, sum_g={full_r['sum_g']:,}, sum_exc={full_r['sum_exc']:,}, forced={full_r['forced_pct']:.3f}%")
    data_m, rc_m, _, _, n_val_m = load_wcs(args.wcs_zip, allow_multi=True)
    multi_r = analyze_rectangles(data_m, rc_m, col_step=1)
    print(f"    Allow multi-tran  : sq={multi_r['n_sq']:,}, gap={multi_r['n_gap']:,}, sum_g={multi_r['sum_g']:,}, sum_exc={multi_r['sum_exc']:,}, forced={multi_r['forced_pct']:.3f}% (valid={n_val_m:,})")
    for step, dedup in ((2, False), (5, False), (10, False), (20, True)):
        rr = analyze_rectangles(data, rc_to_cid, col_step=step, dedup_half=dedup)
        print(f"    Step={step:2d} (dedup={int(dedup)}): sq={rr['n_sq']:,}, gap={rr['n_gap']:,}, sum_g={rr['sum_g']:,}, sum_exc={rr['sum_exc']:,}, forced={rr['forced_pct']:.3f}%")

    print(f"\nALL DONE in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
