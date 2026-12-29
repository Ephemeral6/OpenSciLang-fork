"""Independent verification script for oracle-bones/20261226-103058-gavinnull-d27c.
Reads problems/oracle-bones/data/corpus.json directly without running or importing
author-supplied attachments or repo tool functions.
Usage (from repo root, single-threaded):
  python verify_d27c.py exam
  python verify_d27c.py rel 1
  python verify_d27c.py rel 2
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
SIZES = (1, 2, 4, 8)
SAME_THRESH = 0.6


def load_corpus():
    return json.loads(DATA_PATH.read_text(encoding="utf-8"))


def feat_bag(group):
    c = Counter()
    for line, _ in group:
        c.update(set(line) - {"□", MASK})
    return c


def feat_near(group):
    c = Counter()
    for line, pos in group:
        ln = len(line)
        for d, wt in ((-2, 0.5), (-1, 1.0), (1, 1.0), (2, 0.5)):
            j = pos + d
            tok = line[j] if 0 <= j < ln else ("^" if j < 0 else "$")
            if tok != "□":
                c[(d, tok)] += wt
    return c


def score_cos(bags, use_sqrt=True, use_idf=True):
    n = len(bags)
    if use_idf:
        df = Counter()
        for b in bags:
            for k in b:
                df[k] += 1
        idf = {k: math.log(1.0 + n / v) for k, v in df.items()}
    else:
        idf = None
    vecs, norms = [], []
    for b in bags:
        v = {k: (math.sqrt(val) if use_sqrt else val) * (idf[k] if idf else 1.0) for k, val in b.items()}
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


def run_exam(corpus):
    occ = {}
    all_lines = set()
    for _, lines in corpus:
        for line in lines:
            all_lines.add(tuple(line))
            for ch in set(line):
                if len(ch) == 1 and ch != "□":
                    hidden = [MASK if c == ch else c for c in line]
                    occ.setdefault(ch, []).append((hidden, hidden.index(MASK)))
    pool = sorted(c for c, v in occ.items() if 16 <= len(v) <= 160)

    for label, seeds in (("1-20", range(1, 21)), ("21-40", range(21, 41))):
        right = Counter()
        pair = Counter()
        diff_char = defaultdict(int)
        ties = dup_q = dup_bag_ok = nondup_bag_ok = 0
        ctl = random.Random(202612)
        for seed in seeds:
            rng = random.Random(seed)
            chosen = rng.sample(pool, 60)
            for ch in chosen:
                own = rng.sample(occ[ch], 16)
                groups = [own[8:]] + [rng.sample(occ[c], 8) for c in rng.sample([c for c in pool if c != ch], 4)]
                order = list(range(5))
                rng.shuffle(order)
                given = own[:8]
                choices = [groups[k] for k in order]
                a = order.index(0)
                assert all(tuple(ch if c == MASK else c for c in l) in all_lines for l, _ in given)
                all_g = [given, *choices]
                sb = score_cos([feat_bag(g) for g in all_g])
                sn = score_cos([feat_near(g) for g in all_g])
                sraw = score_cos([feat_bag(g) for g in all_g], use_sqrt=False, use_idf=False)
                ssum = [x + y for x, y in zip(sb, sn)]
                ok_b = sb.index(max(sb)) == a
                ok_n = sn.index(max(sn)) == a
                ok_s = ssum.index(max(ssum)) == a
                ok_r = sraw.index(max(sraw)) == a
                ok_ctl = ctl.randrange(5) == a
                right["bag"] += ok_b
                right["near"] += ok_n
                right["sum"] += ok_s
                right["bag_raw_noidf"] += ok_r
                right["rand"] += ok_ctl
                pair[(ok_n, ok_b)] += 1
                diff_char[ch] += int(ok_n) - int(ok_b)
                ties += sb.count(max(sb)) > 1
                g_tok = {tuple(l) for l, _ in given}
                is_dup = any(tuple(l) in g_tok for l, _ in choices[a])
                if is_dup:
                    dup_q += 1
                    dup_bag_ok += ok_b
                else:
                    nondup_bag_ok += ok_b
        keys = sorted(diff_char)
        brng = random.Random(2026)
        bs = sorted(sum(diff_char[brng.choice(keys)] for _ in keys) for _ in range(5000))
        print(f"seeds {label}: {dict(right)}")
        print(f"  pair (near,bag): {dict(pair)} | ties={ties} | dup={dup_q} bag_ok={dup_bag_ok} nondup_ok={nondup_bag_ok}/{1200-dup_q}")
        print(f"  pool={len(pool)} distinct={len(keys)} near-bag={sum(diff_char.values())} boot95=[{bs[124]}, {bs[4874]}]")


def is_kind(tok, deciphered):
    if tok == "□":
        return False
    return len(tok) == 1 if deciphered else tok.startswith("[")


def build_dedup_usages(corpus, deciphered):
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


def run_rel(corpus, set_num):
    for dec in (True, False):
        occ = build_dedup_usages(corpus, dec)
        for size in SIZES:
            pool = sorted(t for t, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
            rng = random.Random(f"{set_num}-{size}-{dec}")
            qs, ans, chars = [], [], []
            while len(qs) < 600:
                for ch in rng.sample(pool, len(pool))[: 600 - len(qs)]:
                    own = rng.sample(occ[ch], 2 * size)
                    groups = [own[size:]]
                    taken = list(own)
                    for other in rng.sample(pool, len(pool)):
                        if len(groups) == 5:
                            break
                        if other == ch:
                            continue
                        got = []
                        for row in rng.sample(occ[other], len(occ[other])):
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
            bag_ok = near_ok = 0
            diff_char = defaultdict(list)
            for ch, q, a in zip(chars, qs, ans):
                all_g = [q["given"], *q["choices"]]
                sb = score_cos([feat_bag(g) for g in all_g])
                sn = score_cos([feat_near(g) for g in all_g])
                ob = sb.index(max(sb)) == a
                on = sn.index(max(sn)) == a
                bag_ok += ob
                near_ok += on
                diff_char[ch].append(int(ob) - int(on))
            # Paired cluster bootstrap CI for (bag - near)
            keys = sorted(diff_char)
            brng = random.Random(42)
            bs = sorted(
                sum(sum(diff_char[k]) for k in s) / sum(len(diff_char[k]) for k in s)
                for s in ([brng.choice(keys) for _ in keys] for _ in range(2000))
            )
            tag = f"{'dec' if dec else 'und'}-{size}"
            print(f"set{set_num} {tag:6s} pool={len(pool):3d} bag={bag_ok} near={near_ok} "
                  f"bag-near={bag_ok-near_ok:+d} ({(bag_ok-near_ok)/6:+.1f}pp) "
                  f"boot95=[{bs[50]*100:+.1f}pp, {bs[1949]*100:+.1f}pp]")


def main():
    t0 = time.time()
    mode = sys.argv[1]
    corpus = load_corpus()
    if mode == "exam":
        run_exam(corpus)
    elif mode == "rel":
        run_rel(corpus, int(sys.argv[2]))
    print(f"elapsed={time.time()-t0:.2f}s")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
