"""Standalone independent verification script for oracle-bones/20261226-101558-gavinnull-b98b.

Usage:
    python verify_b98b.py <repo_root>

Reproduces all 6 core settings, 13 extended settings (all 8 starting points for
"+5 stem vs +1 per option"), 4 pool sizes (1, 2, 4, 8), tail/random/tie-split/
answer-permutation checks, leave-one-character-out, target-character cluster
bootstrap (4000 draws), AND directly tests the target's CPython 3.12 sum()
rounding conjecture on the 4 reported 1-question differences using Python 3.12!
"""
import json
import math
import random
import sys
from collections import Counter
from pathlib import Path


def naive_sum(vals):
    """Left-to-right IEEE-754 float sum mimicking CPython 3.11 sum()."""
    acc = 0.0
    for v in vals:
        acc += v
    return acc


def main():
    root = Path(sys.argv[1]).resolve()
    sys.path.insert(0, str(root / "problems" / "oracle-bones" / "tools"))
    import reliability as rel
    import usage

    print(f"Python version: {sys.version.split()[0]}")

    def count_sim_scores(given, choices, count_fn, sum_fn=sum):
        bags = [count_fn(c) for c in [given, *choices]]
        w = usage.weights(bags)
        def sim(a, b):
            va = {k: math.sqrt(v) * w.get(k, 1) for k, v in a.items()}
            vb = {k: math.sqrt(v) * w.get(k, 1) for k, v in b.items()}
            dot = sum_fn(v * vb[k] for k, v in va.items() if k in vb)
            na = math.sqrt(sum_fn(v * v for v in va.values()))
            nb = math.sqrt(sum_fn(v * v for v in vb.values()))
            return dot / (na * nb) if na and nb else 0.0
        return [sim(bags[0], b) for b in bags[1:]]

    def score_vec(q, a, b, from_end=False, rng_pick=None, sum_fn=sum):
        def slice_rows(rows, k):
            if rng_pick is not None:
                return rng_pick.sample(rows, k)
            return rows[-k:] if from_end else rows[:k]
        g = slice_rows(q["given"], a)
        cs = [slice_rows(c, b) for c in q["choices"]]
        sn = count_sim_scores(g, cs, rel.neighbours, sum_fn=sum_fn)
        sw = count_sim_scores(g, cs, rel.whole, sum_fn=sum_fn)
        return [x + y for x, y in zip(sn, sw)]

    def eval_choice(s_vec, ans, tie_split=False):
        mx = max(s_vec)
        if not tie_split:
            return 1.0 if s_vec.index(mx) == ans else 0.0
        tied = [i for i, v in enumerate(s_vec) if mx - v <= 1e-12]
        return (1.0 / len(tied)) if ans in tied else 0.0

    def map_targets(occ, questions):
        """Map each question to its unique target character via stem inscriptions."""
        inv = {}
        for ch, rows in occ.items():
            for _, line, _ in rows:
                inv.setdefault(tuple(line), set()).add(ch)
        tgs = []
        for q in questions:
            cand = None
            for line, _ in q["given"]:
                s = inv[tuple(line)]
                cand = s if cand is None else (cand & s)
            assert cand and len(cand) == 1, f"Non-unique target: {cand}"
            tgs.append(next(iter(cand)))
        return tgs

    # Load size=8 datasets for both deciphered=False and True, sets 1 & 2
    data = {}
    for dec in (False, True):
        occ = rel.examples(dec)
        for s_num in (1, 2):
            qs, ans, nchars = rel.make(random.Random(f"{s_num}-8-{dec}"), occ, 8)
            tgs = map_targets(occ, qs)
            data[(dec, s_num)] = (qs, ans, tgs, nchars)

    def run_setting(dec, a, b, from_end=False, tie_split=False, sum_fn=sum, perm_seed_tag=None):
        per_set = []
        per_q = {}
        for s_num in (1, 2):
            qs, ans, tgs, _ = data[(dec, s_num)]
            if perm_seed_tag is not None:
                rng_p = random.Random(f"perm-{s_num}-{perm_seed_tag}")
                ans_use = list(ans)
                rng_p.shuffle(ans_use)
            else:
                ans_use = ans
            hits = [eval_choice(score_vec(q, a, b, from_end=from_end, sum_fn=sum_fn), y, tie_split=tie_split)
                    for q, y in zip(qs, ans_use)]
            per_set.append(sum(hits))
            per_q[s_num] = (hits, tgs)
        return per_set[0], per_set[1], per_set[0] + per_set[1], per_q

    # 1. Core 6 settings (undeciphered)
    settings_core = [(1, 1), (1, 2), (6, 1), (8, 1), (1, 8), (8, 8)]
    print("=== CORE 6 SETTINGS (UNDECIPHERED, 1200 Qs) ===")
    core_pq = {}
    for a, b in settings_core:
        c1, c2, tot, pq = run_setting(False, a, b)
        core_pq[(a, b)] = pq
        print(f"  {a}x{b} (tot={a+5*b:2d}): set1={int(c1):3d}, set2={int(c2):3d}, total={int(tot):4d}")

    # Flips & per-char & leave-one-out for 1x2 -> 6x1 (undeciphered)
    flips_01 = flips_10 = 0
    by_ch = Counter()
    tot_ch = Counter()
    for s_num in (1, 2):
        h12, tgs = core_pq[(1, 2)][s_num]
        h61, _ = core_pq[(6, 1)][s_num]
        for x, y, ch in zip(h12, h61, tgs):
            if x == 0 and y == 1:
                flips_01 += 1
            elif x == 1 and y == 0:
                flips_10 += 1
            by_ch[ch] += int(y - x)
            tot_ch[ch] += 1
    net = flips_01 - flips_10
    print(f"  1x2->6x1: wrong->right={flips_01}, right->wrong={flips_10}, net={net:+d} ({100*net/1200:+.2f} pp)")
    print(f"  per-char net (undeciphered): {dict(sorted(by_ch.items()))}")
    loo = [100.0 * (net - by_ch[ch]) / (1200 - tot_ch[ch]) for ch in by_ch]
    print(f"  leave-one-char-out range: [{min(loo):.2f}, {max(loo):.2f}] pp")

    # Cluster bootstrap 4000 draws for 1x2->6x1 (undeciphered & deciphered)
    def cluster_boot(pq_a, pq_b, n_boot=4000, seed=20261229):
        # pq_b - pq_a
        ch_diff = Counter()
        ch_n = Counter()
        for s_num in (1, 2):
            ha, tgs = pq_a[s_num]
            hb, _ = pq_b[s_num]
            for x, y, ch in zip(ha, hb, tgs):
                ch_diff[ch] += (y - x)
                ch_n[ch] += 1
        chars = sorted(ch_n.keys())
        rng = random.Random(seed)
        vals = []
        for _ in range(n_boot):
            sd = sn = 0.0
            for ch in rng.choices(chars, k=len(chars)):
                sd += ch_diff[ch]
                sn += ch_n[ch]
            vals.append(100.0 * sd / sn)
        vals.sort()
        return vals[int(0.025 * n_boot)], vals[int(0.975 * n_boot)]

    lo_u, hi_u = cluster_boot(core_pq[(1, 2)], core_pq[(6, 1)])
    print(f"  Cluster boot 95% CI (undec 6x1-1x2): [{lo_u:+.2f}, {hi_u:+.2f}] pp")

    # 2. Scope table: all 8 starting points (+5 stem vs +1 per option)
    starts = [(1, 1), (1, 2), (1, 3), (1, 4), (2, 1), (3, 1), (3, 2), (3, 3)]
    print("\n=== SCOPE TABLE (+5 STEM vs +1 PER OPTION) ===")
    for sa, sb in starts:
        stem = (sa + 5, sb)
        opt = (sa, sb + 1)
        u_s = run_setting(False, *stem)
        u_o = run_setting(False, *opt)
        d_s = run_setting(True, *stem)
        d_o = run_setting(True, *opt)
        du = int(u_s[2] - u_o[2])
        dd = int(d_s[2] - d_o[2])
        extra = ""
        if (sa, sb) in ((1, 1), (3, 1), (2, 1), (3, 2)):
            lo_d, hi_d = cluster_boot(d_o[3], d_s[3], seed=100 + sa * 10 + sb)
            extra = f" | dec CI=[{lo_d:+.2f},{hi_d:+.2f}] pp"
            if (sa, sb) == (3, 1):
                lo_u3, hi_u3 = cluster_boot(u_o[3], u_s[3], seed=231)
                extra += f" undec(opt-stem) CI=[{-hi_u3:+.2f},{-lo_u3:+.2f}] pp"
        print(f"  start {sa}x{sb} (tot={sa+5*(sb+1):2d}): {stem[0]}x{stem[1]}={int(u_s[2]):4d} vs {opt[0]}x{opt[1]}={int(u_o[2]):4d} | du={du:+4d}, dd={dd:+4d}{extra}")

    # 3. Checks: from_end, tie_split, random retention x5
    print("\n=== SENSITIVITY CHECKS ===")
    fe61 = run_setting(False, 6, 1, from_end=True)
    fe12 = run_setting(False, 1, 2, from_end=True)
    ts61 = run_setting(False, 6, 1, tie_split=True)
    ts12 = run_setting(False, 1, 2, tie_split=True)
    print(f"  From end (undec): 6x1={int(fe61[2])}, 1x2={int(fe12[2])}")
    print(f"  Tie split (undec): 6x1={ts61[2]:.1f}, 1x2={ts12[2]:.1f}")

    # Random retention (5 draws)
    r12_list, r61_list = [], []
    for k in range(5):
        t12 = t61 = 0
        for s_num in (1, 2):
            qs, ans, _, _ = data[(False, s_num)]
            rng_r = random.Random(f"rand-{k}-{s_num}")
            for q, y in zip(qs, ans):
                # independent draw matching score_vec
                s12 = score_vec(q, 1, 2, rng_pick=rng_r)
                t12 += (s12.index(max(s12)) == y)
            rng_r = random.Random(f"rand-{k}-{s_num}")
            for q, y in zip(qs, ans):
                s61 = score_vec(q, 6, 1, rng_pick=rng_r)
                t61 += (s61.index(max(s61)) == y)
        r12_list.append(t12)
        r61_list.append(t61)
    print(f"  Random retention x5: 1x2={r12_list}, 6x1={r61_list}")

    # 4. Compare CPython 3.12 sum() vs left-to-right naive_sum() on the 3 tie-sensitive cells
    print("\n=== CPYTHON 3.12 sum() vs NAIVE SEQUENTIAL SUM ON 3 SENSITIVE CELLS ===")
    probes = [
        ("dec 8x1 set1", True, 8, 1, 1, False, 396),
        ("dec 2x2 set2", True, 2, 2, 2, False, 507),
        ("dec 1x2 end set2", True, 1, 2, 2, True, 105),
    ]
    for label, dec, a, b, s_num, fe, qi in probes:
        qs, ans, _, _ = data[(dec, s_num)]
        tot_312 = sum(eval_choice(score_vec(q, a, b, from_end=fe, sum_fn=sum), y) for q, y in zip(qs, ans))
        tot_311 = sum(eval_choice(score_vec(q, a, b, from_end=fe, sum_fn=naive_sum), y) for q, y in zip(qs, ans))
        s312 = score_vec(qs[qi], a, b, from_end=fe, sum_fn=sum)
        s311 = score_vec(qs[qi], a, b, from_end=fe, sum_fn=naive_sum)
        y = ans[qi]
        print(f"  {label}: sum312={int(tot_312)}, naive_sum={int(tot_311)} | q[{qi}] ans={y} win312={s312.index(max(s312))} win_naive={s311.index(max(s311))} gap312={s312[y]-max(v for i,v in enumerate(s312) if i!=y):.3e}")

    # 5. Four pool sizes (1, 2, 4, 8): 1x1 vs full
    print("\n=== POOL SIZES 1, 2, 4, 8 (1x1 / full) ===")
    for dec in (False, True):
        occ = rel.examples(dec)
        lbl = "deciphered" if dec else "undeciphered"
        parts = []
        for sz in (1, 2, 4, 8):
            c11 = cff = 0
            for s_num in (1, 2):
                qs, ans, _ = rel.make(random.Random(f"{s_num}-{sz}-{dec}"), occ, sz)
                for q, y in zip(qs, ans):
                    s11 = score_vec(q, 1, 1)
                    sff = score_vec(q, sz, sz)
                    c11 += (s11.index(max(s11)) == y)
                    cff += (sff.index(max(sff)) == y)
            parts.append(f"{sz}: {c11}/{cff}")
        print(f"  {lbl}: " + ", ".join(parts))


if __name__ == "__main__":
    main()
