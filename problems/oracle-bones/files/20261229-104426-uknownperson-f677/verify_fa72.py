"""Independent verification script for oracle-bones/20261226-102205-gavinnull-fa72.
Reads problems/oracle-bones/data/corpus.json directly without running or importing
author-supplied attachments or repo tool functions.
Usage (from repo root, single-threaded):
  python verify_fa72.py main
  python verify_fa72.py paired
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
OFF_2 = ((-2, 0.5), (-1, 1.0), (1, 1.0), (2, 0.5))
OFF_1 = ((-1, 1.0), (1, 1.0))


def load_corpus():
    return json.loads(DATA_PATH.read_text(encoding="utf-8"))


def build_occ(corpus, dedup_exact=False):
    occ = {}
    for _, lines in corpus:
        for line in lines:
            for ch in set(line):
                if len(ch) == 1 and ch != "□":
                    hidden = [MASK if c == ch else c for c in line]
                    pos = hidden.index(MASK)
                    if dedup_exact:
                        key = "".join(hidden)
                        bucket = occ.setdefault(ch, {})
                        if key not in bucket:
                            bucket[key] = (hidden, pos)
                    else:
                        occ.setdefault(ch, []).append((hidden, pos))
    if dedup_exact:
        occ = {c: list(v.values()) for c, v in occ.items()}
    return occ


def make_exam(rng, occ, pool, n=60):
    qs, ans, chars = [], [], []
    chosen = rng.sample(pool, n)
    for ch in chosen:
        own = rng.sample(occ[ch], 16)
        distractors = [rng.sample(occ[c], 8) for c in rng.sample([c for c in pool if c != ch], 4)]
        groups = [own[8:]] + distractors
        order = list(range(5))
        rng.shuffle(order)
        qs.append({"given": own[:8], "choices": [groups[k] for k in order]})
        ans.append(order.index(0))
        chars.append(ch)
    return qs, ans, chars


def make_paired_exam(seed, occ, shared_pool, n=60):
    rc = random.Random(seed)
    rx = random.Random(10**6 + seed)
    qs, ans, chars = [], [], []
    chosen = rc.sample(shared_pool, n)
    for ch in chosen:
        others = rc.sample([c for c in shared_pool if c != ch], 4)
        order = list(range(5))
        rc.shuffle(order)
        own = rx.sample(occ[ch], 16)
        groups = [own[8:]] + [rx.sample(occ[c], 8) for c in others]
        qs.append({"given": own[:8], "choices": [groups[k] for k in order]})
        ans.append(order.index(0))
        chars.append(ch)
    return qs, ans, chars


def feat_near(group, offsets=OFF_2):
    c = Counter()
    for line, pos in group:
        ln = len(line)
        for d, wt in offsets:
            j = pos + d
            tok = line[j] if 0 <= j < ln else ("<" if j < 0 else ">")
            if tok != "□":
                c[(d, tok)] += wt
    return c


def feat_whole(group):
    c = Counter()
    for line, _ in group:
        for tok in set(line) - {"□", MASK}:
            c[tok] += 1
    return c


def score_cos(bags, use_idf=True, use_sqrt=True):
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


def pick_near(q, offsets=OFF_2, use_idf=True, use_sqrt=True):
    s = score_cos([feat_near(g, offsets) for g in [q["given"], *q["choices"]]], use_idf, use_sqrt)
    m = max(s)
    return s.index(m), s.count(m) > 1, s


def main():
    t0 = time.time()
    mode = sys.argv[1]
    corpus = load_corpus()
    occ_orig = build_occ(corpus, dedup_exact=False)
    occ_dedup = build_occ(corpus, dedup_exact=True)
    pool_orig = sorted(c for c, v in occ_orig.items() if 16 <= len(v) <= 160)
    pool_dedup = sorted(c for c, v in occ_dedup.items() if 16 <= len(v) <= 160)
    shared = sorted(set(pool_orig) & set(pool_dedup))

    if mode == "main":
        print(f"pools: orig={len(pool_orig)} dedup={len(pool_dedup)} shared={len(shared)} "
              f"removed={len(set(pool_orig)-set(pool_dedup))} added={len(set(pool_dedup)-set(pool_orig))}")
        per_char = defaultdict(list)
        tok_vs_str_diffs = []
        for label, seeds in (("1-20", range(1, 21)), ("21-40", range(21, 41))):
            r = Counter()
            for seed in seeds:
                qs, ans, chars = make_exam(random.Random(seed), occ_orig, pool_orig)
                ctl = random.Random(90_000 + seed)
                for qi, (ch, q, a) in enumerate(zip(chars, qs, ans)):
                    pred, tied, sn = pick_near(q)
                    ok = pred == a
                    per_char[ch].append(ok)
                    r["main"] += ok
                    r["ties"] += tied
                    r["no_idf_raw_tf"] += pick_near(q, use_idf=False, use_sqrt=False)[0] == a
                    r["only_pm1"] += pick_near(q, offsets=OFF_1)[0] == a
                    r["rand"] += ctl.randrange(5) == a
                    swapped = {"given": qs[(qi + 1) % len(qs)]["given"], "choices": q["choices"]}
                    r["neg_swap"] += pick_near(swapped)[0] == a
                    sw = score_cos([feat_whole(g) for g in [q["given"], *q["choices"]]])
                    r["whole"] += sw.index(max(sw)) == a
                    sb = [x + y for x, y in zip(sn, sw)]
                    r["comb"] += sb.index(max(sb)) == a
                    # Compare string-join duplicate vs token-tuple duplicate
                    gs = {"".join(l) for l, _ in q["given"]}
                    gt = {tuple(l) for l, _ in q["given"]}
                    dup_s = any("".join(l) in gs for l, _ in q["choices"][a])
                    dup_t = any(tuple(l) in gt for l, _ in q["choices"][a])
                    r["dup_s"] += dup_s
                    r["dup_s_ok"] += dup_s and ok
                    r["nodup_s_ok"] += (not dup_s) and ok
                    r["dup_t"] += dup_t
                    r["dup_t_ok"] += dup_t and ok
                    if dup_s != dup_t:
                        # Record the mismatch example
                        for l, _ in q["choices"][a]:
                            js = "".join(l)
                            if js in gs and tuple(l) not in gt:
                                mg = next(gl for gl, _ in q["given"] if "".join(gl) == js)
                                tok_vs_str_diffs.append((seed, qi, ch, mg, l))
                                break
                qs_d, ans_d, _ = make_exam(random.Random(seed), occ_dedup, pool_dedup)
                r["dedup_main"] += sum(pick_near(q)[0] == a for q, a in zip(qs_d, ans_d))
            print(f"set {label}: {dict(r)}")
        if tok_vs_str_diffs:
            print("string-vs-token dup mismatches:")
            for item in tok_vs_str_diffs:
                print(" ", item)
        keys = sorted(per_char)
        tot = sum(len(per_char[k]) for k in keys)
        acc_all = sum(sum(per_char[k]) for k in keys) / tot
        rng = random.Random(2026)
        boots = sorted(
            sum(sum(per_char[k]) for k in s) / sum(len(per_char[k]) for k in s)
            for s in ([rng.choice(keys) for _ in keys] for _ in range(2000))
        )
        char_acc = sorted((sum(v) / len(v), c, sum(v), len(v)) for c, v in per_char.items())
        print(f"chars={len(keys)} total={tot} acc={acc_all:.4f} boot95=[{boots[50]:.4f}, {boots[1949]:.4f}]")
        print(f"perfect_chars={sum(a == 1.0 for a, _, _, _ in char_acc)}")
        print("worst_8:", [(c, f"{ok}/{n}", round(a, 2)) for a, c, ok, n in char_acc[:8]])

    elif mode == "paired":
        diff_by_char = defaultdict(list)
        exam_diffs = []
        tot = Counter()
        for label, seeds in (("1-20", range(1, 21)), ("21-40", range(21, 41))):
            r = Counter()
            for seed in seeds:
                qo, ao, chars = make_paired_exam(seed, occ_orig, shared)
                qd, ad, _ = make_paired_exam(seed, occ_dedup, shared)
                ro = [pick_near(q)[0] == a for q, a in zip(qo, ao)]
                rd = [pick_near(q)[0] == a for q, a in zip(qd, ad)]
                r["orig"] += sum(ro)
                r["dedup"] += sum(rd)
                r["only_orig"] += sum(o and not d for o, d in zip(ro, rd))
                r["only_dedup"] += sum(d and not o for o, d in zip(ro, rd))
                dvec = [int(o) - int(d) for o, d in zip(ro, rd)]
                for ch, dv in zip(chars, dvec):
                    diff_by_char[ch].append(dv)
                exam_diffs.append(sum(dvec) / 60.0)
            tot.update(r)
            print(f"paired {label}: {dict(r)}")
        print(f"paired ALL: {dict(tot)} diff={(tot['orig']-tot['dedup'])/2400:.5f}")
        allv = [v for vs in diff_by_char.values() for v in vs]
        n = len(allv)
        m = sum(allv) / n
        se_q = math.sqrt(sum((v - m) ** 2 for v in allv) / (n - 1) / n)
        me = sum(exam_diffs) / len(exam_diffs)
        se_e = math.sqrt(sum((e - me) ** 2 for e in exam_diffs) / (len(exam_diffs) - 1) / len(exam_diffs))
        keys = sorted(diff_by_char)
        rng = random.Random(2026)
        boots = [
            sum(sum(diff_by_char[k]) for k in s) / sum(len(diff_by_char[k]) for k in s)
            for s in ([rng.choice(keys) for _ in keys] for _ in range(2000))
        ]
        mb = sum(boots) / len(boots)
        se_c = math.sqrt(sum((b - mb) ** 2 for b in boots) / (len(boots) - 1))
        boots.sort()
        print(f"paired mean={m:.5f} se_q={se_q:.5f} se_exam={se_e:.5f} se_char_boot={se_c:.5f} "
              f"boot95=[{boots[50]:.5f}, {boots[1949]:.5f}] (groups={len(keys)})")

    print(f"elapsed={time.time()-t0:.2f}s")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
