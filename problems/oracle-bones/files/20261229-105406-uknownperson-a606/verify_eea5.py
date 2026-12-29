"""Independent verification script for oracle-bones/20261226-150652-ephemeral6-eea5.
Reads problems/oracle-bones/data/corpus.json directly without running or importing
author-supplied scripts or repo tool scoring functions.
Usage (from repo root, single-threaded, PYTHONHASHSEED=0):
  python verify_eea5.py
"""
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import random
import sys
import time

DATA_PATH = Path("problems/oracle-bones/data/corpus.json")
MASK = "◎"
SAME_THRESH = 0.6
STRAT_BOUNDS = (
    (19753, "P1"),
    (22536, "P1附"),
    (26878, "P2"),
    (31968, "P3"),
    (35342, "P4"),
    (39476, "P5"),
)


def stratum_of(piece):
    if piece.startswith("HD"):
        return "HD"
    if piece.startswith("H"):
        num = int(piece[1:])
        for hi, label in STRAT_BOUNDS:
            if num <= hi:
                return label
    raise ValueError(f"Unrecognized piece id: {piece}")


def is_kind(tok, deciphered):
    if tok == "□":
        return False
    return len(tok) == 1 if deciphered else tok.startswith("[")


def load_corpus():
    return json.loads(DATA_PATH.read_text(encoding="utf-8"))


def build_examples(corpus, deciphered):
    raw = {}
    for piece, lines in corpus:
        for line in lines:
            for tok in dict.fromkeys(line):
                if is_kind(tok, deciphered):
                    masked = [MASK if x == tok else x for x in line]
                    wset = frozenset(masked) - {"□", MASK}
                    raw.setdefault(tok, []).append((piece, masked, wset))
    out = {}
    for tok, rows in raw.items():
        kept = []
        for piece, masked, wset in rows:
            lw = len(wset)
            dup = False
            for kp, _, kw in kept:
                if piece == kp:
                    dup = True
                    break
                lk = len(kw)
                if lw < SAME_THRESH * lk or lk < SAME_THRESH * lw:
                    continue
                inter = len(wset & kw)
                if inter >= SAME_THRESH * (lw + lk - inter):
                    dup = True
                    break
            if not dup:
                kept.append((piece, masked, wset))
        out[tok] = kept
    return out


def conflicts(row, taken):
    piece, _, wset = row
    lw = len(wset)
    for tp, _, tw in taken:
        if piece == tp:
            return True
        lt = len(tw)
        if lw < SAME_THRESH * lt or lt < SAME_THRESH * lw:
            continue
        inter = len(wset & tw)
        if inter >= SAME_THRESH * (lw + lt - inter):
            return True
    return False


def make_questions(rng, occ, size, n=600):
    pool = sorted(c for c, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
    qs, ans, chars, meta = [], [], [], []
    while len(qs) < n:
        for ch in rng.sample(pool, len(pool))[: n - len(qs)]:
            own = rng.sample(occ[ch], 2 * size)
            groups = [own[size:]]
            taken = list(own)
            for other in rng.sample(pool, len(pool)):
                if len(groups) == 5:
                    break
                if other == ch:
                    continue
                cand = occ[other]
                got = []
                for row in rng.sample(cand, len(cand)):
                    if not conflicts(row, taken + got):
                        got.append(row)
                        if len(got) == size:
                            break
                if len(got) == size:
                    groups.append(got)
                    taken.extend(got)
            order = rng.sample(range(5), 5)
            fmt = lambda rows: [(r[1], r[1].index(MASK)) for r in rows]
            qs.append({"given": fmt(own[:size]), "choices": [fmt(groups[k]) for k in order]})
            ans.append(order.index(0))
            chars.append(ch)
            meta.append((own[:size], own[size:]))
    return qs, ans, chars, meta, pool


def feat_ctx(group):
    f = Counter()
    for line, pos in group:
        ln = len(line)
        for d, wt in ((-2, 0.5), (-1, 1.0), (1, 1.0), (2, 0.5)):
            j = pos + d
            tok = line[j] if 0 <= j < ln else ("^" if j < 0 else "$")
            if tok != "□":
                f[(d, tok)] += wt
    return f


def feat_whole(group):
    f = {}
    for line, _ in group:
        for tok in set(line) - {"□", MASK}:
            f[tok] = f.get(tok, 0) + 1
    return f


def cosine_scores(bags):
    n = len(bags)
    df = Counter()
    for b in bags:
        for k in b:
            df[k] += 1
    idf = {k: math.log(1.0 + n / v) for k, v in df.items()}
    vecs, norms = [], []
    for b in bags:
        v = {k: math.sqrt(val) * idf[k] for k, val in b.items()}
        vecs.append(v)
        norms.append(math.sqrt(sum(x * x for x in v.values())))
    v0, n0 = vecs[0], norms[0]
    out = []
    for v, nv in zip(vecs[1:], norms[1:]):
        if not n0 or not nv:
            out.append(0.0)
        else:
            dot = sum(x * v[k] for k, x in v0.items() if k in v)
            out.append(dot / (n0 * nv))
    return out


def combined_pick(q):
    all_g = [q["given"], *q["choices"]]
    sc = cosine_scores([feat_ctx(g) for g in all_g])
    sw = cosine_scores([feat_whole(g) for g in all_g])
    sb = [x + y for x, y in zip(sc, sw)]
    return sb.index(max(sb))


def cluster_ci(items, stat_fn, reps=2000, seed=2026):
    by_cluster = defaultdict(list)
    for item in items:
        by_cluster[item[0]].append(item)
    keys = sorted(by_cluster)
    rng = random.Random(seed)
    vals = []
    for _ in range(reps):
        sample = [x for k in (rng.choice(keys) for _ in keys) for x in by_cluster[k]]
        vals.append(stat_fn(sample))
    vals.sort()
    return vals[int(0.025 * reps)], vals[int(0.975 * reps) - 1]


def draw_distractors(rng, occ, pool, ch, size, target_counts, taken, balanced):
    groups = []
    tk = list(taken)
    for other in rng.sample(pool, len(pool)):
        if len(groups) == 4:
            return groups
        if other == ch:
            continue
        rows = occ[other]
        got = []
        if balanced:
            need = dict(target_counts)
            for row in rng.sample(rows, len(rows)):
                st = stratum_of(row[0])
                if need.get(st, 0) > 0 and not conflicts(row, tk + got):
                    got.append(row)
                    need[st] -= 1
                    if len(got) == size:
                        break
            if len(got) < size:
                got = []
        else:
            for row in rng.sample(rows, len(rows)):
                if not conflicts(row, tk + got):
                    got.append(row)
                    if len(got) == size:
                        break
        if got:
            groups.append(got)
            tk.extend(got)
    return groups if len(groups) == 4 else None


def main():
    t0 = time.time()
    corpus = load_corpus()

    # 1. Stratum counts
    scnt = Counter(stratum_of(piece) for piece, _ in corpus)
    print("strata_pieces:", dict(sorted(scnt.items())))

    # 2. Verify tq26t, yo5h3, and quoted lines
    for sign in ("[tq26t]", "[yo5h3]"):
        sts = Counter()
        prev_zai = 0
        for piece, lines in corpus:
            st = stratum_of(piece)
            for line in lines:
                for i, tok in enumerate(line):
                    if tok == sign:
                        sts[st] += 1
                        if i > 0 and line[i - 1] == "在":
                            prev_zai += 1
        print(f"sign {sign}: strata={dict(sts)} prev_zai={prev_zai}")
    for piece, lines in corpus:
        if piece in ("HD217", "H33134", "H8058"):
            for li, line in enumerate(lines, 1):
                s = "".join(line)
                if any(k in s for k in ("tq26t", "yo5h3")):
                    print(f"quote {piece} L{li}: 「{s}」")

    # 3. Reproduce sets 1 & 2, cross-stratum table, and 1 independent balanced redraw (plus 14 cell-set diffs)
    cross_all = defaultdict(list)
    bal_pairs_by_cell = defaultdict(list)
    neg_cell_sets = 0
    total_cell_sets = 0
    pooled_pairs = []

    for dec in (True, False):
        occ = build_examples(corpus, dec)
        kind = "dec" if dec else "und"
        for size in (1, 2, 4, 8):
            orig_sum = 0
            for set_num in (1, 2):
                rng = random.Random(f"{set_num}-{size}-{dec}")
                qs, ans, chars, meta, pool = make_questions(rng, occ, size, 600)
                rights = [combined_pick(q) == a for q, a in zip(qs, ans)]
                orig_sum += sum(rights)
                brng = random.Random(f"w6-{set_num}-{size}-{dec}")
                bal_ok = ctl_ok = bal_n = 0
                for q, a, ch, ok, (g_rows, c_rows) in zip(qs, ans, chars, rights, meta):
                    sg = Counter(stratum_of(r[0]) for r in g_rows)
                    sc = Counter(stratum_of(r[0]) for r in c_rows)
                    if not (set(sg) & set(sc)):
                        cross_all[(kind, size)].append((ch, ok))
                    taken = g_rows + c_rows
                    b_groups = draw_distractors(brng, occ, pool, ch, size, sc, taken, balanced=True)
                    c_groups = draw_distractors(brng, occ, pool, ch, size, sc, taken, balanced=False)
                    if b_groups is None or c_groups is None:
                        continue
                    fmt = lambda rows: [(r[1], r[1].index(MASK)) for r in rows]
                    cg_fmt = fmt(c_rows)
                    def eval_groups(groups):
                        order = brng.sample(range(5), 5)
                        allg = [cg_fmt] + [fmt(x) for x in groups]
                        return combined_pick({"given": q["given"], "choices": [allg[k] for k in order]}) == order.index(0)
                    ob = eval_groups(b_groups)
                    oc = eval_groups(c_groups)
                    bal_ok += ob
                    ctl_ok += oc
                    bal_n += 1
                    bal_pairs_by_cell[(kind, size)].append((ch, int(ob), int(oc)))
                    pooled_pairs.append((f"{kind}{size}-{ch}", int(ob), int(oc)))
                if bal_n > 0:
                    total_cell_sets += 1
                    if bal_ok < ctl_ok:
                        neg_cell_sets += 1
                print(f"{kind}-{size}-s{set_num}: orig={sum(rights)} bal_n={bal_n} ctl={ctl_ok} bal={bal_ok} diff={bal_ok-ctl_ok:+d}")
            print(f"  SUM {kind}-{size}: orig={orig_sum}")

    print("\n=== cross-stratum (no shared stratum) ===")
    for key in (("und", 1), ("dec", 1), ("dec", 2), ("und", 2), ("dec", 4), ("und", 4), ("dec", 8), ("und", 8)):
        items = cross_all[key]
        if not items:
            print(f"{key}: 0/0")
            continue
        ok = sum(x[1] for x in items)
        n = len(items)
        nc = len({x[0] for x in items})
        lo, hi = cluster_ci(items, lambda s: sum(x[1] for x in s) / len(s) * 100)
        print(f"{key}: {ok}/{n} ({ok/n*100:.1f}%) chars={nc} CI=[{lo:.1f}%, {hi:.1f}%]")

    print("\n=== balanced vs unrestricted (pooled sets 1+2) ===")
    for key in (("dec", 1), ("dec", 2), ("dec", 4), ("dec", 8), ("und", 1), ("und", 2), ("und", 4)):
        pairs = bal_pairs_by_cell[key]
        n = len(pairs)
        bc = sum(p[1] for p in pairs)
        cc = sum(p[2] for p in pairs)
        d = (bc - cc) / n * 100
        lo, hi = cluster_ci(pairs, lambda s: (sum(p[1] for p in s) - sum(p[2] for p in s)) / len(s) * 100)
        print(f"{key}: n={n} ctl={cc} bal={bc} diff={d:+.1f}pp CI=[{lo:+.1f}, {hi:+.1f}]")
    pn = len(pooled_pairs)
    pbc = sum(p[1] for p in pooled_pairs)
    pcc = sum(p[2] for p in pooled_pairs)
    pd = (pbc - pcc) / pn * 100
    plo, phi = cluster_ci(pooled_pairs, lambda s: (sum(p[1] for p in s) - sum(p[2] for p in s)) / len(s) * 100)
    print(f"POOLED 7 cells: n={pn} ctl={pcc} ({pcc/pn*100:.1f}%) bal={pbc} ({pbc/pn*100:.1f}%) diff={pd:+.2f}pp CI=[{plo:+.1f}, {phi:+.1f}]")
    print(f"cell-sets negative: {neg_cell_sets}/{total_cell_sets}")
    print(f"elapsed={time.time()-t0:.2f}s")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
