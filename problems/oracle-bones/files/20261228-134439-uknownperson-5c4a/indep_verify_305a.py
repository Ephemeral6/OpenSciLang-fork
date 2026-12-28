#!/usr/bin/env python3
"""Independent single-threaded verification of 20261227-022948-gavinnull-305a.
Uses ONLY the repository's oracle-bones benchmark tools (reliability.py, usage.py).
Does NOT import or run breakage.py, recheck.py, or recheck2.py.
"""
import collections
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4] if (Path(__file__).resolve().parents[4] / "problems" / "oracle-bones" / "tools").exists() else Path.cwd()
sys.path.insert(0, str(ROOT / "problems" / "oracle-bones" / "tools"))
import reliability as rel
import usage as usg


def i1_score(line, pos):
    """Count legible immediate neighbours (-1, +1). Start/end of line count as legible (^, $)."""
    cnt = 0
    for off in (-1, 1):
        j = pos + off
        if j < 0 or j >= len(line):
            cnt += 1
        elif line[j] != "□":
            cnt += 1
    return cnt


def tie_split_score(q, ans):
    s = [a + b for a, b in zip(rel.scores(q, rel.neighbours), rel.scores(q, rel.whole))]
    mx = max(s)
    best = [i for i, v in enumerate(s) if v == mx]
    return (1.0 / len(best)) if ans in best else 0.0


def first_max_score(q, ans):
    return 1.0 if rel.combined(q) == ans else 0.0


def blank_ctx(line, pos, radius):
    new_line = list(line)
    changed = 0
    if radius == "all":
        for i, ch in enumerate(new_line):
            if i != pos and ch != "□":
                new_line[i] = "□"
                changed += 1
    elif radius == "zero":
        return ["□", "□", "◎", "□", "□"], 2, 2
    else:
        for off in range(-radius, radius + 1):
            if off == 0:
                continue
            j = pos + off
            if 0 <= j < len(new_line) and new_line[j] != "□":
                new_line[j] = "□"
                changed += 1
    return new_line, pos, changed


def cluster_boot_diff(rows, rng, n_boot=2000):
    """rows: list of (target_char, i1, score). Bootstrap by target_char."""
    by_ch = collections.defaultdict(list)
    for ch, i1, sc in rows:
        by_ch[ch].append((i1, sc))
    chars = list(by_ch.keys())
    diffs = []
    p0s = []
    for _ in range(n_boot):
        s0 = c0 = s2 = c2 = 0
        for ch in rng.choices(chars, k=len(chars)):
            for i1, sc in by_ch[ch]:
                if i1 == 0:
                    s0 += sc; c0 += 1
                elif i1 == 2:
                    s2 += sc; c2 += 1
        if c0 > 0:
            p0s.append(s0 / c0)
        if c0 > 0 and c2 > 0:
            diffs.append((s0 / c0) - (s2 / c2))
    diffs.sort()
    p0s.sort()
    return (diffs[int(0.025 * len(diffs))], diffs[int(0.975 * len(diffs))]), (p0s[int(0.025 * len(p0s))], p0s[int(0.975 * len(p0s))])


def map_target_chars(occ, size):
    """Map exact (tuple(line), pos) -> set of candidate target chars matching pool."""
    pool = sorted(c for c, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
    # Use object identity of the inner list just like reliability.make preserves row refs!
    line_owner = {}
    for ch in pool:
        for piece, line, _ in occ[ch]:
            line_owner[id(line)] = ch
    return line_owner


def main():
    print("=== INDEPENDENT VERIFICATION: 20261227-022948-gavinnull-305a ===")
    # 1. Positive control: built-in first-max on sets 1 & 2, size 1 & 2
    print("\n[1. Positive control: built-in combined() first-max correct counts]")
    occ_map = {True: rel.examples(True), False: rel.examples(False)}
    for dec in (True, False):
        lbl = "deciphered" if dec else "undeciphered"
        for sz in (1, 2):
            counts = []
            for snum in (1, 2):
                qs, ans, _ = rel.make(random.Random(f"{snum}-{sz}-{dec}"), occ_map[dec], sz)
                right = sum(rel.combined(q) == a for q, a in zip(qs, ans))
                counts.append(right)
            print(f"  {lbl:12s} size={sz}: set1={counts[0]}, set2={counts[1]}, sum={sum(counts)}")

    # 2. Main size=1 pooled analysis (sets 1 & 2, 1200 questions per class)
    print("\n[2. Main size=1 pooled I1 stratification (tie-split U) & cluster bootstrap]")
    rng_boot = random.Random(20261228)
    for dec in (True, False):
        lbl = "deciphered" if dec else "undeciphered"
        occ = occ_map[dec]
        owner = map_target_chars(occ, 1)
        rows = []
        fm_by_i1 = collections.defaultdict(list)
        inj = {k: [] for k in ("inj1", "inj2", "injall", "injzero")}
        inj1_by_chg = collections.defaultdict(list)
        base_by_chg = collections.defaultdict(list)
        by_set = {1: collections.defaultdict(list), 2: collections.defaultdict(list)}
        correct_i1 = collections.defaultdict(list)

        for snum in (1, 2):
            qs, ans, _ = rel.make(random.Random(f"{snum}-1-{dec}"), occ, 1)
            for q, a in zip(qs, ans):
                gline, gpos = q["given"][0]
                ch = owner[id(gline)]
                i1 = i1_score(gline, gpos)
                sc = tie_split_score(q, a)
                fm = first_max_score(q, a)
                rows.append((ch, i1, sc))
                fm_by_i1[i1].append(fm)
                by_set[snum][i1].append(sc)
                # Correct choice I1
                cline, cpos = q["choices"][a][0]
                correct_i1[i1_score(cline, cpos)].append(sc)
                # Error injections
                for key, rad in [("inj1", 1), ("inj2", 2), ("injall", "all"), ("injzero", "zero")]:
                    nl, np_, chg = blank_ctx(gline, gpos, rad)
                    q_mod = {"given": [[nl, np_]], "choices": q["choices"]}
                    scm = tie_split_score(q_mod, a)
                    inj[key].append(scm)
                    if key == "inj1":
                        inj1_by_chg[chg].append(scm)
                        base_by_chg[chg].append(sc)

        u_mean = sum(x[2] for x in rows) / len(rows)
        print(f"\n  {lbl.upper()} (N={len(rows)}, overall U={100*u_mean:.2f}%):")
        for i1 in (0, 1, 2):
            sub = [x for x in rows if x[1] == i1]
            n_ch = len({x[0] for x in sub})
            acc = 100 * sum(x[2] for x in sub) / len(sub)
            fm_acc = 100 * sum(fm_by_i1[i1]) / len(fm_by_i1[i1])
            s1_acc = 100 * sum(by_set[1][i1]) / len(by_set[1][i1])
            s2_acc = 100 * sum(by_set[2][i1]) / len(by_set[2][i1])
            print(f"    I1={i1}: n={len(sub):3d} ({n_ch:3d} chars), tie-split={acc:.1f}% (set1={s1_acc:.1f}%, set2={s2_acc:.1f}%), first-max={fm_acc:.1f}%")
        ci_diff, ci_p0 = cluster_boot_diff(rows, rng_boot, 2000)
        p0 = sum(x[2] for x in rows if x[1] == 0) / sum(1 for x in rows if x[1] == 0)
        p2 = sum(x[2] for x in rows if x[1] == 2) / sum(1 for x in rows if x[1] == 2)
        print(f"    I1=0 - I1=2 = {100*(p0-p2):+.1f} pp (95% cluster CI [{100*ci_diff[0]:.1f}, {100*ci_diff[1]:.1f}])")
        print(f"    I1=0 95% cluster CI: [{100*ci_p0[0]:.1f}%, {100*ci_p0[1]:.1f}%]")
        print(f"    Correct-group I1=0: {100*sum(correct_i1[0])/len(correct_i1[0]):.1f}% (n={len(correct_i1[0])}) vs I1=2: {100*sum(correct_i1[2])/len(correct_i1[2]):.1f}% (n={len(correct_i1[2])})")
        print("    Error injections: " + ", ".join(f"{k}={100*sum(v)/len(v):.2f}%" for k, v in inj.items()))
        for chg in (0, 1, 2):
            b = 100 * sum(base_by_chg[chg]) / len(base_by_chg[chg])
            a_ = 100 * sum(inj1_by_chg[chg]) / len(inj1_by_chg[chg])
            print(f"      inj1 blanked={chg} chars (n={len(base_by_chg[chg]):3d}): {b:.1f}% -> {a_:.1f}% ({a_-b:+.1f} pp)")

    # 3. Undeciphered singletons (exact count from usage.corpus)
    print("\n[3. Undeciphered single-occurrence characters (raw corpus counts)]")
    occ_raw = collections.defaultdict(list)
    for piece, lines in usg.corpus():
        for line in lines:
            for idx, ch in enumerate(line):
                if ch.startswith("["):
                    occ_raw[ch].append((piece, line, idx))
    singles = {ch: rows[0] for ch, rows in occ_raw.items() if len(rows) == 1}
    cnt_i1 = collections.Counter(i1_score(line, idx) for _, line, idx in singles.values())
    print(f"  Total undeciphered singletons: {len(singles)}, I1 counts: I1=0:{cnt_i1[0]}, I1=1:{cnt_i1[1]}, I1=2:{cnt_i1[2]}")


if __name__ == "__main__":
    main()
