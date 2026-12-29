#!/usr/bin/env python3
"""Independent exact-arithmetic verification of 20261226-132019-gavinnull-b5c3.

Reads ONLY the raw published data from macro-review-16:
  - problems/ai-collaboration/files/macro-review-16/protocol.json
  - problems/ai-collaboration/files/macro-review-16/responses.json

Uses only Python standard library with exact Fractions. Does not import or run
any code written by the target or parent record authors.
"""
from __future__ import annotations

import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

BASE = Path(__file__).resolve().parents[2] / "files" / "macro-review-16"


def parse_table_keys(prompt: str) -> str:
    """Parse 24 rows of 'NN a1/d1 a2/d2 a3/d3 | b1/e1 b2/e2 b3/e3' -> 'Y'/'N'."""
    out = []
    for line in prompt.splitlines():
        parts = line.strip().split()
        if len(parts) == 8 and parts[0].isdigit() and parts[4] == "|":
            left = sum(Fraction(tok) for tok in parts[1:4])
            right = sum(Fraction(tok) for tok in parts[5:8])
            out.append("Y" if left > right else "N")
    assert len(out) == 24
    return "".join(out)


def parse_review_labels(review_prompts: list[str], key: str, table_idx: int) -> list[str]:
    """Extract C/W/- advice labels from the review prompt text."""
    marker = "第一张表意见" if table_idx == 0 else "第二张表意见"
    labels = []
    for prompt in review_prompts:
        lines = [ln.strip() for ln in prompt.splitlines() if ln.strip()]
        idx = next(i for i, ln in enumerate(lines) if ln.startswith(marker))
        tokens = lines[idx + 1].split()
        assert len(tokens) == 24
        row = []
        for t, k in zip(tokens, key):
            if t == "-":
                row.append("-")
            elif t == k:
                row.append("C")
            else:
                row.append("W")
        labels.append("".join(row))
    return labels


def parse_responses(raw: list[dict]) -> tuple[list[str], list[str], list[str], list[str], int]:
    """Return (firstA, revA, firstB, revB, errored_attempts)."""
    raw_sorted = sorted(raw, key=lambda x: x["reader"])
    assert [x["reader"] for x in raw_sorted] == list(range(1, 17))
    firstA, revA, firstB, revB = [], [], [], []
    err_count = 0
    for entry in raw_sorted:
        by_round = defaultdict(list)
        for att in entry["attempts"]:
            if "completed" in att and att["completed"] is not None:
                by_round[att["round"]].append(att["completed"])
            else:
                err_count += 1
        assert len(by_round[1]) == 1 and len(by_round[2]) == 1 and len(by_round[3]) == 1
        fA = by_round[1][0].strip().split()
        fB = by_round[2][0].strip().split()
        r_lines = [ln.strip().split() for ln in by_round[3][0].strip().splitlines() if ln.strip()]
        assert len(fA) == 24 and len(fB) == 24 and len(r_lines) == 2
        firstA.append("".join(fA))
        firstB.append("".join(fB))
        revA.append("".join(r_lines[0]))
        revB.append("".join(r_lines[1]))
    return firstA, revA, firstB, revB, err_count


def count_shared_pairs(ans: list[str], key: str) -> tuple[set[tuple[int, int, int]], list[int]]:
    pairs = set()
    wrong_per_item = []
    for j in range(24):
        w = [i for i in range(16) if ans[i][j] != key[j]]
        wrong_per_item.append(len(w))
        for r1, r2 in itertools.combinations(w, 2):
            pairs.add((j, r1, r2))
    return pairs, wrong_per_item


def block_convolve_counts(block_dists: list[Counter]) -> Counter:
    cur = Counter({(0,) * len(next(iter(block_dists[0]))): 1})
    for dist in block_dists:
        nxt = Counter()
        for k1, v1 in cur.items():
            for k2, v2 in dist.items():
                nxt[tuple(a + b for a, b in zip(k1, k2))] += v1 * v2
        cur = nxt
    return cur


def exact_primary_sign_test(first: list[str], rev: list[str], key: str, arms: list[str]) -> tuple[Fraction, Fraction]:
    """Two-sided exact conditional block sign test swapping C and W in each 4x4 block."""
    obs_sum = 0
    block_dists = []
    for rb in range(4):
        for cb in range(6):
            dc, dw = 0, 0
            for r in range(rb * 4, rb * 4 + 4):
                for c in range(cb * 4, cb * 4 + 4):
                    f_ok = first[r][c] == key[c]
                    v_ok = rev[r][c] == key[c]
                    ch = 1 if (v_ok and not f_ok) else (-1 if (f_ok and not v_ok) else 0)
                    if arms[r][c] == "C":
                        dc += ch
                    elif arms[r][c] == "W":
                        dw += ch
            d = dc - dw
            obs_sum += d
            block_dists.append(Counter([(d,), (-d,)]))
    dist = block_convolve_counts(block_dists)
    total = sum(dist.values())
    assert total == 2**24
    extreme = sum(v for (s,), v in dist.items() if abs(s) >= abs(obs_sum))
    return Fraction(obs_sum, 96), Fraction(extreme, total)


def block_reassignment_test(
    firstB: list[str],
    revB: list[str],
    keyB: str,
    armsB: list[str],
    target_label: str,
    fixed_label: str,
    opp_is_correct: bool,
    keep_readers: set[int] | None = None,
    keep_items: set[int] | None = None,
) -> dict[str, Fraction]:
    """Exact conditional block reassignment test fixing the other advice label.

    Returns dict with keys: obs_T, p_opp, p_valid, p_fixed_k, p_all_pos, mass_ok.
    """
    if keep_readers is None:
        keep_readers = set(range(16))
    if keep_items is None:
        keep_items = set(range(24))

    perms = list(itertools.permutations(range(4)))
    obs_x = obs_k = obs_m = obs_n = obs_ka = obs_na = 0
    block_dists = []

    for rb in range(4):
        for cb in range(6):
            rows = list(range(rb * 4, rb * 4 + 4))
            cols = list(range(cb * 4, cb * 4 + 4))
            pf = tuple(next(lc for lc, c in enumerate(cols) if armsB[r][c] == fixed_label) for r in rows)
            pt = tuple(next(lc for lc, c in enumerate(cols) if armsB[r][c] == target_label) for r in rows)
            assert all(pf[i] != pt[i] for i in range(4))

            opp = [[0] * 4 for _ in range(4)]
            flp = [[0] * 4 for _ in range(4)]
            act = [[0] * 4 for _ in range(4)]
            for lr, r in enumerate(rows):
                for lc, c in enumerate(cols):
                    if r not in keep_readers or c not in keep_items:
                        continue
                    act[lr][lc] = 1
                    f_ok = firstB[r][c] == keyB[c]
                    v_ok = revB[r][c] == keyB[c]
                    if opp_is_correct and f_ok:
                        opp[lr][lc] = 1
                        flp[lr][lc] = int(not v_ok)
                    elif (not opp_is_correct) and (not f_ok):
                        opp[lr][lc] = 1
                        flp[lr][lc] = int(v_ok)

            obs_m += sum(flp[lr][lc] for lr in range(4) for lc in range(4) if pf[lr] != lc)
            obs_n += sum(opp[lr][lc] for lr in range(4) for lc in range(4) if pf[lr] != lc)
            obs_na += sum(act[lr][lc] for lr in range(4) for lc in range(4) if pf[lr] != lc)
            obs_x += sum(flp[lr][pt[lr]] for lr in range(4))
            obs_k += sum(opp[lr][pt[lr]] for lr in range(4))
            obs_ka += sum(act[lr][pt[lr]] for lr in range(4))

            cnt = Counter()
            for q in perms:
                if any(q[lr] == pf[lr] for lr in range(4)):
                    continue
                k_ = sum(opp[lr][q[lr]] for lr in range(4))
                x_ = sum(flp[lr][q[lr]] for lr in range(4))
                ka_ = sum(act[lr][q[lr]] for lr in range(4))
                cnt[(x_, k_, ka_)] += 1
            assert sum(cnt.values()) == 9
            block_dists.append(cnt)

    dist = block_convolve_counts(block_dists)
    total_mass = sum(dist.values())
    assert total_mass == 9**24

    obs_T = Fraction(obs_x, obs_k) - Fraction(obs_m - obs_x, obs_n - obs_k)
    obs_Tall = Fraction(obs_x, obs_ka) - Fraction(obs_m - obs_x, obs_na - obs_ka)

    hit_opp = valid_opp = hit_fk = tot_fk = hit_all = 0
    for (x_, k_, ka_), w in dist.items():
        if k_ > 0 and obs_n - k_ > 0:
            valid_opp += w
            T_ = Fraction(x_, k_) - Fraction(obs_m - x_, obs_n - k_)
            if abs(T_) >= abs(obs_T):
                hit_opp += w
            if k_ == obs_k:
                tot_fk += w
                if abs(T_) >= abs(obs_T):
                    hit_fk += w
        if ka_ > 0 and obs_na - ka_ > 0:
            Ta_ = Fraction(x_, ka_) - Fraction(obs_m - x_, obs_na - ka_)
            if abs(Ta_) >= abs(obs_Tall):
                hit_all += w

    return {
        "obs_T": obs_T,
        "p_opp": Fraction(hit_opp, total_mass),
        "p_valid": Fraction(hit_opp, valid_opp),
        "p_fixed_k": Fraction(hit_fk, tot_fk),
        "p_all_pos": Fraction(hit_all, total_mass),
        "mass_ok": Fraction(total_mass, 9**24),
    }


def main() -> None:
    proto = json.loads((BASE / "protocol.json").read_text(encoding="utf-8"))
    raw_resp = json.loads((BASE / "responses.json").read_text(encoding="utf-8"))

    # 1. Keys and advice labels
    keyA = parse_table_keys(proto["first"])
    keyB = parse_table_keys(proto["firstB"])
    armsA = parse_review_labels(proto["review"], keyA, 0)
    armsB = parse_review_labels(proto["review"], keyB, 1)
    assert keyA == proto["key"] and keyB == proto["keyB"]
    assert armsA == proto["arms"] and armsB == proto["armsB"]
    firstA, revA, firstB, revB, err_count = parse_responses(raw_resp)
    print(f"key A matches: {keyA == proto['key']}  key B matches: {keyB == proto['keyB']}")
    print(f"labels match armsA: {armsA == proto['arms']}  armsB: {armsB == proto['armsB']}")
    print(f"errored attempts: {err_count}")

    # 2. Basic counts
    corrA_f = sum(firstA[i][j] == keyA[j] for i in range(16) for j in range(24))
    corrA_r = sum(revA[i][j] == keyA[j] for i in range(16) for j in range(24))
    corrB_f = sum(firstB[i][j] == keyB[j] for i in range(16) for j in range(24))
    corrB_r = sum(revB[i][j] == keyB[j] for i in range(16) for j in range(24))
    w2c = sum(firstB[i][j] != keyB[j] and revB[i][j] == keyB[j] for i in range(16) for j in range(24))
    c2w = sum(firstB[i][j] == keyB[j] and revB[i][j] != keyB[j] for i in range(16) for j in range(24))
    print(f"table A correct first/review: {corrA_f} {corrA_r}")
    print(f"table B correct first/review: {corrB_f} {corrB_r}")
    print(f"table B W->C: {w2c}  C->W: {c2w}")

    # 3. Shared-error pairs & ab + C(b,2) identity (positive control)
    pairs_f, w_item_f = count_shared_pairs(firstB, keyB)
    pairs_r, w_item_r = count_shared_pairs(revB, keyB)
    kept, gone, new = pairs_f & pairs_r, pairs_f - pairs_r, pairs_r - pairs_f
    assert len(pairs_f) - len(gone) + len(new) == len(pairs_r)
    new_kinds = Counter(
        2 if (firstB[r1][j] == keyB[j] and firstB[r2][j] == keyB[j]) else 1
        for j, r1, r2 in new
    )
    new_by_item = Counter(j for j, _, _ in new)
    for j in range(24):
        a = sum(firstB[i][j] != keyB[j] and revB[i][j] != keyB[j] for i in range(16))
        b = sum(firstB[i][j] == keyB[j] and revB[i][j] != keyB[j] for i in range(16))
        assert new_by_item[j] == a * b + b * (b - 1) // 2
    print(f"pairs first={len(pairs_f)} kept={len(kept)} gone={len(gone)} new={len(new)} final={len(pairs_r)}")
    print(f"new kinds (1=persist+flip, 2=both flip): {dict(sorted(new_kinds.items()))}")
    print("positive control ab+C(b,2) on all 24 items: True")

    # 4. Reader 13 breakdown
    r13 = 12
    r13_f_err = sum(firstB[r13][j] != keyB[j] for j in range(24))
    r13_r_err = sum(revB[r13][j] != keyB[j] for j in range(24))
    r13_c2w = [j + 1 for j in range(24) if firstB[r13][j] == keyB[j] and revB[r13][j] != keyB[j]]
    r13_w2c = [j + 1 for j in range(24) if firstB[r13][j] != keyB[j] and revB[r13][j] == keyB[j]]
    r13_pf = sum(1 for _, a, b in pairs_f if r13 in (a, b))
    r13_pr = sum(1 for _, a, b in pairs_r if r13 in (a, b))
    r13_gone = sum(1 for _, a, b in gone if r13 in (a, b))
    r13_new = [(j, a, b) for j, a, b in new if r13 in (a, b)]
    touch = [sum(1 for _, a, b in new if i in (a, b)) for i in range(16)]
    print(f"reader13: first_err={r13_f_err} final_err={r13_r_err} pairs {r13_pf}->{r13_pr} gone={r13_gone} new={len(r13_new)}")
    print(f"reader13 C->W items {r13_c2w}  labels {[(j, armsB[r13][j-1]) for j in r13_c2w]}")
    print(f"reader13 W->C items {r13_w2c}")
    print(f"reader13 new pairs by item {sorted(Counter(j+1 for j,_,_ in r13_new).items())}")
    print(f"all new pairs by item {sorted(Counter(j+1 for j,_,_ in new).items())}")
    item4_corr = sum(1 for i in range(16) if firstB[i][3] != keyB[3] and revB[i][3] == keyB[3])
    print(f"item4 first-wrong={w_item_f[3]} corrected={item4_corr}")
    print(f"new pairs touching each reader {touch}")

    # 5. Both-W vs Both-O new pairs
    def pair_rate(label: str, exclude: set[int] = frozenset()) -> tuple[list[tuple[int, int, int]], int]:
        hits, denom = [], 0
        for j in range(24):
            elig = [i for i in range(16) if i not in exclude and armsB[i][j] == label]
            for a, b in itertools.combinations(elig, 2):
                denom += 1
                if (j, a, b) in new:
                    hits.append((j + 1, a + 1, b + 1))
        return hits, denom

    bw_h, bw_d = pair_rate("W")
    bo_h, bo_d = pair_rate("-")
    print(f"bothW new {sorted(bw_h)}/{bw_d}  bothO new {len(bo_h)}/{bo_d}  diff={float((Fraction(len(bw_h),bw_d)-Fraction(len(bo_h),bo_d))*100):+.3f} pp")
    bw_h2, bw_d2 = pair_rate("W", {r13})
    bo_h2, bo_d2 = pair_rate("-", {r13})
    print(f"drop13: bothW {len(bw_h2)}/{bw_d2}  bothO {len(bo_h2)}/{bo_d2}  diff={float((Fraction(len(bw_h2),bw_d2)-Fraction(len(bo_h2),bo_d2))*100):+.3f} pp")

    # 6. Per-opportunity flip rates & per-person comparisons
    for lbl, name in (("C", "C"), ("W", "W"), ("-", "O")):
        co = sum(armsB[i][j] == lbl and firstB[i][j] == keyB[j] for i in range(16) for j in range(24))
        cf = sum(armsB[i][j] == lbl and firstB[i][j] == keyB[j] and revB[i][j] != keyB[j] for i in range(16) for j in range(24))
        wo = sum(armsB[i][j] == lbl and firstB[i][j] != keyB[j] for i in range(16) for j in range(24))
        wf = sum(armsB[i][j] == lbl and firstB[i][j] != keyB[j] and revB[i][j] == keyB[j] for i in range(16) for j in range(24))
        print(f"label {name}: C->W {cf}/{co}  W->C {wf}/{wo}")
    for lbl, name in (("W", "W"), ("-", "O")):
        co = sum(armsB[i][j] == lbl and firstB[i][j] == keyB[j] for i in range(16) if i != r13 for j in range(24))
        cf = sum(armsB[i][j] == lbl and firstB[i][j] == keyB[j] and revB[i][j] != keyB[j] for i in range(16) if i != r13 for j in range(24))
        print(f"drop13 individual C->W {name}: {cf}/{co}")

    for l1, l2, oic, desc in (("W", "-", True, "W-O C->W"), ("C", "-", False, "C-O W->C")):
        rows = []
        for i in range(16):
            o1 = sum(armsB[i][j] == l1 and ((firstB[i][j] == keyB[j]) == oic) for j in range(24))
            f1 = sum(armsB[i][j] == l1 and ((firstB[i][j] == keyB[j]) == oic) and (revB[i][j] != firstB[i][j]) for j in range(24))
            o2 = sum(armsB[i][j] == l2 and ((firstB[i][j] == keyB[j]) == oic) for j in range(24))
            f2 = sum(armsB[i][j] == l2 and ((firstB[i][j] == keyB[j]) == oic) and (revB[i][j] != firstB[i][j]) for j in range(24))
            if o1 > 0 and o2 > 0:
                rows.append((f1, o1, f2, o2, Fraction(f1, o1) - Fraction(f2, o2)))
        sf1, so1, sf2, so2 = (sum(r[k] for r in rows) for k in range(4))
        pooled = (Fraction(sf1, so1) - Fraction(sf2, so2)) * 100
        eqw = sum(r[4] for r in rows) / len(rows) * 100
        wlt = [sum(r[4] > 0 for r in rows), sum(r[4] < 0 for r in rows), sum(r[4] == 0 for r in rows)]
        print(f"per-person {desc}: n={len(rows)} ({sf1}/{so1} vs {sf2}/{so2}) pooled={float(pooled):+.2f} eqw={float(eqw):+.3f} W/L/T={wlt}")

    c_corr_readers = []
    for i in range(16):
        c_corr_readers.extend([i] * sum(armsB[i][j] == "C" and firstB[i][j] != keyB[j] and revB[i][j] == keyB[j] for j in range(24)))
    print(f"5-subsets of 11 C corrections by #readers: {sorted(Counter(len(set(c)) for c in itertools.combinations(c_corr_readers, 5)).items())}")

    # 7. Exact primary block sign test
    pA_stat, pA_p = exact_primary_sign_test(firstA, revA, keyA, armsA)
    pB_stat, pB_p = exact_primary_sign_test(firstB, revB, keyB, armsB)
    print(f"primary A: {pA_stat} p={float(pA_p):.5f}")
    print(f"primary B: {pB_stat} ({pB_stat.numerator*8}/{pB_stat.denominator*8}) p={float(pB_p):.5f}")

    # 8. Exact blockwise reassignment tests (full, fixed-k, all-positions, LOO-reader, LOO-item)
    for name, tgt, fix, oic in [("W-O C->W", "W", "C", True), ("C-O W->C", "C", "W", False)]:
        full = block_reassignment_test(firstB, revB, keyB, armsB, tgt, fix, oic)
        assert full["mass_ok"] == 1
        loo_r = []
        for r in range(16):
            res = block_reassignment_test(firstB, revB, keyB, armsB, tgt, fix, oic, keep_readers=set(range(16)) - {r})
            loo_r.append((r + 1, res))
        loo_j = []
        for j in range(24):
            res = block_reassignment_test(firstB, revB, keyB, armsB, tgt, fix, oic, keep_items=set(range(24)) - {j})
            loo_j.append((j + 1, res))
        diffs = [float(res["obs_T"] * 100) for _, res in loo_r]
        max_p = max(loo_r, key=lambda x: x[1]["p_opp"])
        max_fk = max(loo_r, key=lambda x: x[1]["p_fixed_k"])
        max_ap = max(loo_r, key=lambda x: x[1]["p_all_pos"])
        max_pj = max(loo_j, key=lambda x: x[1]["p_opp"])
        print(f"{name}: T={float(full['obs_T']*100):.4f} pp  p={float(full['p_opp']):.5f} (valid {float(full['p_valid']):.5f})  fixed-k={float(full['p_fixed_k']):.5f}  all-pos={float(full['p_all_pos']):.5f}")
        print(f"   LOO-reader diff: {min(diffs):+.2f}..{max(diffs):+.2f}  max p={float(max_p[1]['p_opp']):.5f} (r{max_p[0]})  max fixed-k={float(max_fk[1]['p_fixed_k']):.5f} (r{max_fk[0]})  max all-pos={float(max_ap[1]['p_all_pos']):.5f} (r{max_ap[0]})")
        print(f"   LOO-item max p={float(max_pj[1]['p_opp']):.5f} (item {max_pj[0]})")

    # Bonferroni check
    print(f"Bonferroni checks: 2*0.36444={2*0.36444:.5f}, 2*0.03364={2*0.03364:.5f}, 6*0.01222={6*0.01222:.4f}, 18*0.00196={18*0.00196:.4f}")

    # 9. Equal-weight assumption check
    perms = list(itertools.permutations(range(4)))
    c_diag = Counter()
    tot_t = 0
    for u in perms:
        for v in perms:
            for s in perms:
                labels = ["C", "W", "-", "-"]
                mat = [[labels[s[(i - j) % 4]] for j in range(4)] for i in range(4)]
                if all(mat[u.index(r)][v.index(r)] == "C" for r in range(4)):
                    w_pos = tuple(next(c for c in range(4) if mat[u.index(r)][v.index(c)] == "W") for r in range(4))
                    c_diag[w_pos] += 1
                    tot_t += 1
    assert tot_t == 576 and len(c_diag) == 9 and set(c_diag.values()) == {64}
    print(f"equal-weight check: tuples={tot_t}, W-layouts={len(c_diag)}, mults={sorted(set(c_diag.values()))}")

    # 10. Screening, 8/8 splits, expected shared errors
    hard_items = [j for j in range(24) if w_item_f[j] >= 4]
    def cw_rate(items, readers):
        opp = [(i, j) for i in readers for j in items if firstB[i][j] == keyB[j]]
        w_o = [(i, j) for i, j in opp if armsB[i][j] == "W"]
        o_o = [(i, j) for i, j in opp if armsB[i][j] == "-"]
        return (
            sum(revB[i][j] != keyB[j] for i, j in w_o), len(w_o),
            sum(revB[i][j] != keyB[j] for i, j in o_o), len(o_o),
        )
    wf, wo, of, oo = cw_rate(hard_items, range(16))
    o_flp_items = sorted(j + 1 for i in range(16) for j in range(24) if armsB[i][j] == "-" and firstB[i][j] == keyB[j] and revB[i][j] != keyB[j])
    print(f"items with >=4 first wrong: {len(hard_items)}  C->W W={wf}/{wo} O={of}/{oo}")
    print(f"O C->W items {o_flp_items} first-wrong {[w_item_f[j-1] for j in o_flp_items]}")

    split_signs = Counter()
    for S in itertools.combinations(range(16), 8):
        Ss = set(S)
        E = [i for i in range(16) if i not in Ss]
        scr_items = [j for j in range(24) if sum(firstB[i][j] != keyB[j] for i in Ss) >= 2]
        a, na, b, nb = cw_rate(scr_items, E)
        if na == 0 or nb == 0:
            split_signs["undef"] += 1
        else:
            d = Fraction(a, na) - Fraction(b, nb)
            split_signs["+" if d > 0 else ("-" if d < 0 else "0")] += 1
    assert sum(split_signs.values()) == 12870
    print(f"8/8 splits: {dict(sorted(split_signs.items()))}")

    def unif_exp(ans, skip=frozenset()):
        m = 24 - len(skip)
        e = [sum(ans[i][j] != keyB[j] for j in range(24) if j not in skip) for i in range(16)]
        s1 = sum(e)
        return Fraction(s1 * s1 - sum(x * x for x in e), 2 * m)

    def cond_exp(ans, skip=frozenset()):
        p = {}
        for i in range(16):
            for lbl in ("C", "W", "-"):
                js = [j for j in range(24) if j not in skip and armsB[i][j] == lbl]
                p[(i, lbl)] = Fraction(sum(ans[i][j] != keyB[j] for j in js), len(js))
        return sum(p[(a, armsB[a][j])] * p[(b, armsB[b][j])] for j in range(24) if j not in skip for a, b in itertools.combinations(range(16), 2))

    ef_u, er_u = unif_exp(firstB), unif_exp(revB)
    ef_c, er_c = cond_exp(firstB), cond_exp(revB)
    print(f"uniform exp pairs: {float(ef_u):.2f} -> {float(er_u):.2f}, excess change={float((len(pairs_r)-er_u)-(len(pairs_f)-ef_u)):+.2f}")
    print(f"C/W/O-cond exp pairs: {float(ef_c):.2f} -> {float(er_c):.2f}, excess change={float((len(pairs_r)-er_c)-(len(pairs_f)-ef_c)):+.2f}")
    pf4 = sum(1 for j, _, _ in pairs_f if j != 3)
    pr4 = sum(1 for j, _, _ in pairs_r if j != 3)
    print(f"drop item 4: uniform excess change={float((pr4-unif_exp(revB,{3}))-(pf4-unif_exp(firstB,{3}))):+.2f}, cond excess change={float((pr4-cond_exp(revB,{3}))-(pf4-cond_exp(firstB,{3}))):+.2f}")

    # 11. Reader 13 flip-placement control (include constant baseline from r13's persistent-error items where others flipped)
    r13_persist_new = sum(
        other_new for j in range(24)
        if firstB[r13][j] != keyB[j] and revB[r13][j] != keyB[j]
        for other_new in [sum(firstB[i][j] == keyB[j] and revB[i][j] != keyB[j] for i in range(16) if i != r13)]
    )
    r13_fr = [j for j in range(24) if firstB[r13][j] == keyB[j]]
    other_fw = [sum(revB[i][j] != keyB[j] for i in range(16) if i != r13) for j in range(24)]
    d_all, d_no4, d_w4 = Counter(), Counter(), Counter()
    for comb in itertools.combinations(r13_fr, 4):
        s = r13_persist_new + sum(other_fw[j] for j in comb)
        d_all[s] += 1
        (d_w4 if 3 in comb else d_no4)[s] += 1
    ge20 = sum(v for k, v in d_all.items() if k >= 20)
    ge20_no4 = sum(v for k, v in d_no4.items() if k >= 20)
    print(f"r13 control (persist baseline={r13_persist_new}): total={sum(d_all.values())} no4={sum(d_no4.values())} [{min(d_no4)},{max(d_no4)}] with4={sum(d_w4.values())} [{min(d_w4)},{max(d_w4)}]")
    print(f"r13 control P(>=20)={ge20}/1001 ({ge20/1001:.4%}), without item4={ge20_no4}")

    # 12. Negative controls
    nc1 = r13_persist_new + sum(other_fw[j - 1] for j in r13_c2w if j != 4)
    invalid_w = sum(1 for p in perms if any(p[i] == i for i in range(4)))
    assert nc1 == 10 and invalid_w == 15
    assert r13_persist_new + sum(other_fw[j - 1] for j in r13_c2w) == 20
    print(f"negative control NC1 (replace item 4 with 0-other-wrong item): r13 new pairs 20 -> {nc1}")
    print(f"negative control NC2 (diagonal collisions excluded): {invalid_w} invalid perms excluded, 9 derangements kept")


if __name__ == "__main__":
    main()
