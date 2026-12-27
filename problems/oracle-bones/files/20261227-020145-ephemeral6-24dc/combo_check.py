"""独立复核 20261226-153126-gavinnull-2999：用法 + 著录层的组合。
在仓库根目录运行：PYTHONHASHSEED=0 python3 combo_check.py 输出.json [--rank]
出题与用法评分直接调用 problems/oracle-bones/tools/reliability.py；著录层划分、组合、选 λ、置换对照、
整群区间与全字池排序均为自写（未参考原记录的 combo.py）。只用 Python 标准库。
"""
import sys, json, math, random
from collections import Counter

sys.path.insert(0, "problems/oracle-bones/tools")
import reliability as R
from usage import corpus

LAMBDAS = [0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.25, 1.5, 2, 3, 5]
EPS = 1e-9


def st(p):
    """《合集》册次编号段（CiNii BN05177578），HD 单列。"""
    if p.startswith("HD"):
        return "HD"
    n = int(p[1:])
    for hi, s in ((19753, "P1"), (22536, "P1附"), (26878, "P2"), (31968, "P3"), (35342, "P4"), (39476, "P5")):
        if n <= hi:
            return s
    raise ValueError(p)


def cos(a, b):
    dot = sum(v * b.get(k, 0) for k, v in a.items())
    na = math.sqrt(sum(v * v for v in a.values()))
    nb = math.sqrt(sum(v * v for v in b.values()))
    return dot / (na * nb) if na and nb else 0.0


def credit(scores, k):
    """选最高分；并列平分。"""
    m = max(scores)
    top = [i for i, s in enumerate(scores) if s >= m - EPS]
    return 1 / len(top) if k in top else 0.0


def build(seed_perm=None):
    pieces = [p for p, _ in corpus()]
    lab = {p: st(p) for p in pieces}
    perm = None
    if seed_perm is not None:
        rng = random.Random(seed_perm)
        vals = [lab[p] for p in pieces]
        rng.shuffle(vals)
        perm = dict(zip(pieces, vals))
    return lab, perm


def questions(lab, perm):
    """返回 {(set, dec, size): [题记录]}，每题记录 U、S、S_perm、答案位置、目标字、同层与否、是否含 HD。"""
    out = {}
    for dec in (True, False):
        occ = R.examples(dec)
        piece_of = {id(r[1]): r[0] for rows in occ.values() for r in rows}
        char_of = {id(r[1]): c for c, rows in occ.items() for r in rows}
        for size in R.SIZES:
            for number in (1, 2):
                qs, ans, nchars = R.make(random.Random(f"{number}-{size}-{dec}"), occ, size)
                recs = []
                for q, a in zip(qs, ans):
                    u = [x + y for x, y in zip(R.scores(q, R.neighbours), R.scores(q, R.whole))]
                    first = u.index(max(u)) == a  # 内置方法计分（第一个最大值）
                    groups = [q["given"]] + q["choices"]
                    pcs = [[piece_of[id(l)] for l, _ in g] for g in groups]
                    sv = [Counter(lab[p] for p in g) for g in pcs]
                    pv = [Counter(perm[p] for p in g) for g in pcs]
                    s = [cos(sv[0], v) for v in sv[1:]]
                    sp = [cos(pv[0], v) for v in pv[1:]]
                    same = bool(set(sv[0]) & set(sv[1 + a]))
                    hd = any(lab[p] == "HD" for g in pcs for p in g)
                    recs.append(dict(ch=char_of[id(q["given"][0][0])], a=a, u=u, s=s, sp=sp, first=first, same=same, hd=hd))
                out[(number, dec, size)] = recs
                print(number, dec, size, "builtin", sum(r["first"] for r in recs), flush=True)
    return out


def tally(recs, lam, key="s"):
    U = sum(credit(r["u"], r["a"]) for r in recs)
    S = sum(credit(r[key], r["a"]) for r in recs)
    C = sum(credit([x + lam * y for x, y in zip(r["u"], r[key])], r["a"]) for r in recs)
    return U, S, C


def boot(recs, f, n=2000, seed=7):
    """按目标字整群重抽，返回 f(题子集) 的百分点 95% 区间。f 返回每题的差值列表。"""
    by = {}
    for r in recs:
        by.setdefault(r["ch"], []).append(r)
    chars = sorted(by)
    rng = random.Random(seed)
    vals = []
    for _ in range(n):
        sample = [r for c in (rng.choice(chars) for _ in chars) for r in by[c]]
        d = f(sample)
        vals.append(100 * sum(d) / len(d))
    vals.sort()
    return round(vals[int(0.025 * n)], 2), round(vals[int(0.975 * n) - 1], 2)


def diffs(lam, a_key, b_key, skey="s"):
    def g(r, which):
        if which == "U":
            return credit(r["u"], r["a"])
        if which == "S":
            return credit(r[skey], r["a"])
        return credit([x + lam * y for x, y in zip(r["u"], r[skey])], r["a"])
    return lambda recs: [g(r, a_key) - g(r, b_key) for r in recs]


def summary(recs, lam, skey="s"):
    if not recs:
        return dict(n=0)
    U, S, C = tally(recs, lam, skey)
    return dict(n=len(recs), chars=len({r["ch"] for r in recs}), U=round(U, 2), S=round(S, 2), C=round(C, 2),
                CmU=boot(recs, diffs(lam, "C", "U", skey)), CmS=boot(recs, diffs(lam, "C", "S", skey)))


def rank_test(lab, lam, sizes=(1, 2)):
    """全字池排序：正确组与同字池每个其他字各抽一组比较。"""
    res = {}
    for dec in (True, False):
        occ = R.examples(dec)
        piece_of = {id(r[1]): r[0] for rows in occ.values() for r in rows}
        rowobj = {id(r[1]): r for rows in occ.values() for r in rows}
        char_of = {id(r[1]): c for c, rows in occ.items() for r in rows}
        for size in sizes:
            pool = sorted(c for c, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
            recs = []
            for number in (1, 2):
                qs, ans, _ = R.make(random.Random(f"{number}-{size}-{dec}"), occ, size)
                rng = random.Random(f"rank-{number}-{size}-{dec}")
                for q, a in zip(qs, ans):
                    ch = char_of[id(q["given"][0][0])]
                    given, right = q["given"], q["choices"][a]
                    taken = [rowobj[id(l)] for l, _ in given + right]
                    cands = [right]
                    for other in pool:
                        if other == ch:
                            continue
                        got = R.pick(rng, occ[other], size, taken)  # 不与题干、正确组同片或重复；候选之间不互相排斥
                        if got:
                            cands.append([[l, l.index("◎")] for _, l, _ in got])
                    groups = [given] + cands
                    nb = [R.neighbours(g) for g in groups]
                    wh = [R.whole(g) for g in groups]
                    wn, ww = R.weights(nb), R.weights(wh)
                    u = [R.similarity(nb[0], b, wn) + R.similarity(wh[0], b2, ww) for b, b2 in zip(nb[1:], wh[1:])]
                    sv = [Counter(lab[piece_of[id(l)]] for l, _ in g) for g in groups]
                    s = [cos(sv[0], v) for v in sv[1:]]
                    c = [x + lam * y for x, y in zip(u, s)]

                    def rk(sc):
                        hi = sum(1 for x in sc[1:] if x > sc[0] + EPS)
                        eq = sum(1 for x in sc[1:] if abs(x - sc[0]) <= EPS)
                        return hi + 1 + eq / 2, (1 / (1 + eq) if hi == 0 else 0.0)
                    ru, tu = rk(u); rc, tc = rk(c); rs, ts = rk(s)
                    recs.append(dict(ch=ch, n=len(cands), ru=ru, rc=rc, rs=rs, tu=tu, tc=tc, ts=ts))
            def mean(k):
                return round(sum(r[k] for r in recs) / len(recs), 4)
            def bd(k1, k2, f=lambda x: x):
                return boot(recs, lambda rr: [f(r[k1]) - f(r[k2]) for r in rr])
            res[f"{'dec' if dec else 'und'}-{size}"] = dict(
                n=len(recs), chars=len({r['ch'] for r in recs}), mean_candidates=round(sum(r['n'] for r in recs) / len(recs), 1),
                top1_U=mean("tu"), top1_C=mean("tc"), top1_S=mean("ts"),
                mrr_U=round(sum(1 / r["ru"] for r in recs) / len(recs), 4), mrr_C=round(sum(1 / r["rc"] for r in recs) / len(recs), 4),
                mrr_S=round(sum(1 / r["rs"] for r in recs) / len(recs), 4),
                median_rank_U=sorted(r["ru"] for r in recs)[len(recs) // 2], median_rank_C=sorted(r["rc"] for r in recs)[len(recs) // 2],
                top1_CmU_ci=bd("tc", "tu"), mrr_CmU_ci=bd("rc", "ru", lambda x: 1 / x))
            print("rank", dec, size, res[f"{'dec' if dec else 'und'}-{size}"], flush=True)
    return res


def main():
    outpath = sys.argv[1]
    lab, perm = build(seed_perm="L04-permute-1")
    print("strata", Counter(lab.values()))
    data = questions(lab, perm)
    # 只在第 1 组上选 λ
    grid1 = {lam: round(sum(tally(data[(1, d, s)], lam)[2] for d in (True, False) for s in R.SIZES), 2) for lam in LAMBDAS}
    best = max(grid1.values())
    lam = min(l for l, v in grid1.items() if v == best)
    grid2 = {l: round(sum(tally(data[(2, d, s)], l)[2] for d in (True, False) for s in R.SIZES), 2) for l in LAMBDAS}
    out = dict(strata=Counter(lab.values()), grid_set1=grid1, grid_set2=grid2, lam=lam, cells={}, set2={})
    for d in (True, False):
        for s in R.SIZES:
            recs = data[(1, d, s)] + data[(2, d, s)]
            k = f"{'dec' if d else 'und'}-{s}"
            cell = summary(recs, lam)
            cell["builtin_first"] = sum(r["first"] for r in recs)
            cell["perm"] = summary(recs, lam, "sp")
            cell["same"] = summary([r for r in recs if r["same"]], lam)
            cell["cross"] = summary([r for r in recs if not r["same"]], lam)
            cell["no_hd"] = summary([r for r in recs if not r["hd"]], lam)
            out["cells"][k] = cell
            out["set2"][k] = [round(x, 2) for x in tally(data[(2, d, s)], lam)]
            print(k, json.dumps(cell, ensure_ascii=False), flush=True)
    if "--rank" in sys.argv:
        out["rank"] = rank_test(lab, lam)
    json.dump(out, open(outpath, "w", encoding="utf-8"), ensure_ascii=False, indent=1)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
