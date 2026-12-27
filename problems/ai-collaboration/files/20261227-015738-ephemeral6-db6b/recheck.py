"""独立复算 macro-review-16 的计数，用于验证 20261226-100732-gavinnull-430c。只用标准库，只读文件。
用法：python -I recheck.py DIR   （DIR 为 macro-review-16 的附件目录，含 protocol.json 与 responses.json）"""
import sys, os, re, json, copy
from fractions import Fraction as F
from math import comb

def table(text):
    rows = []
    for line in text.splitlines():
        m = re.match(r"\s*(\d\d)\s+(.+?)\s*\|\s*(.+?)\s*$", line)
        if m:
            a = [F(*map(int, x.split("/"))) for x in m.group(2).split()]
            b = [F(*map(int, x.split("/"))) for x in m.group(3).split()]
            rows.append((a, b))
    assert len(rows) == 24
    return rows

def yes(a, b):
    """A 的等权平均严格大于 B：精确分数一种算法，整数通分另一种。"""
    f = sum(a) / 3 > sum(b) / 3
    na = [x.numerator for x in a]; da = [x.denominator for x in a]
    nb = [x.numerator for x in b]; db = [x.denominator for x in b]
    D = 1
    for d in da + db: D *= d
    i = sum(n * (D // d) for n, d in zip(na, da)) > sum(n * (D // d) for n, d in zip(nb, db))
    assert f == i
    return "Y" if f else "N"

def cues(review, which):
    """从复核提示中取第 which 张表的意见行。"""
    lines = review.splitlines()
    idx = [k for k, l in enumerate(lines) if "意见（01 至 24 顺序）" in l]
    toks = lines[idx[which] + 1].split()
    assert len(toks) == 24
    return toks

def fisher(a, b, c, d):
    """2x2 表 [[a,b],[c,d]] 的双侧 Fisher 精确 p：概率不大于观测值的表概率之和。"""
    r1, c1, n = a + b, a + c, a + b + c + d
    def p(x): return F(comb(c1, x) * comb(n - c1, r1 - x), comb(n, r1))
    obs = p(a)
    lo, hi = max(0, r1 + c1 - n), min(r1, c1)
    return sum(p(x) for x in range(lo, hi + 1) if p(x) <= obs)

def analyse(P, Rs, verbose=True):
    out = {}
    pr = print if verbose else (lambda *a, **k: None)
    for t, (tk, kk, ak, rnd, line) in enumerate([("first", "key", "arms", 1, 0), ("firstB", "keyB", "armsB", 2, 1)]):
        key = "".join(yes(a, b) for a, b in table(P[tk]))
        ok = key == P[kk]
        pr(f"\n#### 第{'一二'[t]}张表  参考答案 {key}  与 {kk} 相同：{ok}")
        assert ok, "参考答案与 key 不符"
        first, rev, lab = {}, {}, {}
        fails = 0
        for R in Rs:
            r = R["reader"]
            done = {}
            for at in R["attempts"]:
                if "completed" in at: done[at["round"]] = at["completed"]
                else: fails += 1
            first[r] = done[rnd].split()
            rev[r] = done[3].split("\n")[line].split()
            cue = cues(P["review"][r - 1], t)
            lab[r] = ["O" if c == "-" else ("C" if c == key[i] else "W") for i, c in enumerate(cue)]
            assert len(first[r]) == 24 and len(rev[r]) == 24
        arms = {r: "".join({"O": "-"}.get(x, x) for x in lab[r]) for r in lab}
        pr("失败请求（无 completed 的尝试）", fails, "；分组与", ak, "相同：", [arms[r] for r in sorted(arms)] == P[ak])
        readers = sorted(first)
        # 设计检查
        okd = all(lab[r].count("C") == 6 and lab[r].count("W") == 6 for r in readers) and \
              all(sum(lab[r][i] == "C" for r in readers) == 4 and sum(lab[r][i] == "W" for r in readers) == 4 for i in range(24))
        blocks = [(range(4 * u + 1, 4 * u + 5), range(4 * v, 4 * v + 4)) for u in range(4) for v in range(6)]
        okb = all(all(sum(lab[r][i] == s for i in its) == 1 for r in rs for s in "CW") and
                  all(sum(lab[r][i] == s for r in rs) == 1 for i in its for s in "CW") for rs, its in blocks)
        pr("每人 6C/6W、每题 4C/4W：", okd, "；24 块内每行每列恰 1C1W：", okb)
        corr = lambda ans, r, i: ans[r][i] == key[i]
        pr("首答正确", sum(corr(first, r, i) for r in readers for i in range(24)), "/384；复核正确", sum(corr(rev, r, i) for r in readers for i in range(24)), "/384")
        tab = {}
        for g in "CWO":
            cells = [(r, i) for r in readers for i in range(24) if lab[r][i] == g]
            f0 = sum(corr(first, r, i) for r, i in cells); f1 = sum(corr(rev, r, i) for r, i in cells)
            rw = [(r, i + 1) for r, i in cells if corr(first, r, i) and not corr(rev, r, i)]
            wr = [(r, i + 1) for r, i in cells if not corr(first, r, i) and corr(rev, r, i)]
            tab[g] = dict(n=len(cells), f0=f0, f1=f1, rw=rw, wr=wr)
            pr(f"  组 {g}: 首答 {f0}/{len(cells)} 复核 {f1}/{len(cells)} 改错 {len(rw)}/{f0} 改对 {len(wr)}/{len(cells) - f0}")
            if g in "WO":
                for kv in "NY":
                    den = sum(1 for r, i in cells if corr(first, r, i) and key[i] == kv)
                    num = sum(1 for r, i in rw if key[i - 1] == kv)
                    pr(f"     参考答案 {kv}：改错 {num}/{den}")
        net = lambda g, rs=readers, its=range(24): sum(corr(rev, r, i) - corr(first, r, i) for r in rs for i in its if lab[r][i] == g)
        main = F(net("C") - net("W"), 96)
        d = [net("C", rs, its) - net("W", rs, its) for rs, its in blocks]
        assert sum(d) == net("C") - net("W")
        # 精确符号翻转分布
        dist = {0: 1}
        for x in d:
            nd = {}
            for s, c in dist.items():
                for y in (x, -x):
                    nd[s + y] = nd.get(s + y, 0) + c
            dist = nd
        obs = abs(sum(d))
        tail = sum(c for s, c in dist.items() if abs(s) >= obs)
        pr(f"主要指标 {main} = {float(main) * 100:.2f} 个百分点；双侧尾部 {tail}/{2 ** 24} = {tail / 2 ** 24:.4f}")
        lo_r = [F(net("C", [x for x in readers if x != q]) - net("W", [x for x in readers if x != q]), 90) for q in readers]
        lo_i = [F(net("C", readers, [x for x in range(24) if x != q]) - net("W", readers, [x for x in range(24) if x != q]), 92) for q in range(24)]
        pr(f"留一读者 {float(min(lo_r)) * 100:.2f} 至 {float(max(lo_r)) * 100:.2f}；留一题 {float(min(lo_i)) * 100:.2f} 至 {float(max(lo_i)) * 100:.2f}")
        def pairs(ans, g=None):
            n = k = 0
            for i in range(24):
                rs = [r for r in readers if g is None or lab[r][i] == g]
                for a in range(len(rs)):
                    for b in range(a + 1, len(rs)):
                        n += 1; k += (not corr(ans, rs[a], i)) and (not corr(ans, rs[b], i))
            return k, n
        pr("共同错误对 首答 %d/%d 复核 %d/%d" % (*pairs(first), *pairs(rev)))
        for g in "CWO":
            pr(f"  组内 {g}: %d/%d -> %d/%d" % (*pairs(first, g), *pairs(rev, g)))
        wrong_after = [sum(not corr(rev, r, i) for r in readers) for i in range(24)]
        i4 = 3
        pr(f"第 4 题复核后错 {wrong_after[i4]} 人，{comb(wrong_after[i4], 2)} 对；复核后最多错的题 {wrong_after.index(max(wrong_after)) + 1}")
        # 430c 新增论断
        changes = {r: sum(first[r][i] != rev[r][i] for i in range(24)) for r in readers}
        pr("每人改动次数", changes)
        pr("错误意见下改错（读者, 题）", tab["W"]["rw"], "；无提示改错", tab["O"]["rw"], "；正确意见改错", tab["C"]["rw"])
        bad = {r for r, _ in tab["W"]["rw"]}
        n_wo = sum(1 for r in readers if r not in bad for i in range(24) if lab[r][i] == "W" and corr(first, r, i))
        k_wo = sum(1 for r, _ in tab["W"]["rw"] if r not in bad)
        pr(f"去掉这些读者 {sorted(bad)} 后错误意见下改错 {k_wo}/{n_wo}")
        a, b = len(tab["W"]["rw"]), tab["W"]["f0"] - len(tab["W"]["rw"])
        c, e = len(tab["O"]["rw"]), tab["O"]["f0"] - len(tab["O"]["rw"])
        fp = fisher(a, b, c, e)
        pr(f"Fisher 双侧 p（{a}/{a + b} 对 {c}/{c + e}）= {float(fp):.4f}")
        ch = lambda g: sum(first[r][i] != rev[r][i] for r in readers for i in range(24) if lab[r][i] == g)
        pr(f"改动：C {ch('C')}/96，W {ch('W')}/96，有提示 {ch('C') + ch('W')}/192，无提示 {ch('O')}/192")
        cue_ans = {r: cues(P["review"][r - 1], t) for r in readers}
        dis = [(r, i) for r in readers for i in range(24) if lab[r][i] != "O" and first[r][i] != cue_ans[r][i]]
        agr = [(r, i) for r in readers for i in range(24) if lab[r][i] != "O" and first[r][i] == cue_ans[r][i]]
        pr(f"首答与意见不一致时改动 {sum(first[r][i] != rev[r][i] for r, i in dis)}/{len(dis)}；一致时 {sum(first[r][i] != rev[r][i] for r, i in agr)}/{len(agr)}")
        flip = {"Y": "N", "N": "Y"}
        for name, rule in [("全部不改", lambda r, i: first[r][i]), ("有提示就跟随", lambda r, i: cue_ans[r][i] if lab[r][i] != "O" else first[r][i]),
                           ("有提示就反选", lambda r, i: flip[cue_ans[r][i]] if lab[r][i] != "O" else first[r][i])]:
            sim = {r: [rule(r, i) for i in range(24)] for r in readers}
            s = sum((sim[r][i] == key[i]) - corr(first, r, i) for r in readers for i in range(24) if lab[r][i] == "C") - \
                sum((sim[r][i] == key[i]) - corr(first, r, i) for r in readers for i in range(24) if lab[r][i] == "W")
            pr(f"  模拟 {name}：主要指标 {s}/96 = {s / 96 * 100:.2f} 个百分点")
        out[t] = dict(main=main, tab=tab, changes=changes)
    return out

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    d = sys.argv[1]
    P = json.load(open(os.path.join(d, "protocol.json"), encoding="utf-8"))
    Rs = json.load(open(os.path.join(d, "responses.json"), encoding="utf-8"))
    print("正对照 比较器：", yes([F(1, 2)] * 3, [F(1, 3)] * 3), yes([F(1, 3)] * 3, [F(1, 2)] * 3), yes([F(1, 2)] * 3, [F(1, 2)] * 3), "（应为 Y N N）")
    print("正对照 Fisher [[3,0],[0,3]]：", fisher(3, 0, 0, 3), "（应为 1/10）")
    base = analyse(P, Rs)
    print("\n#### 负对照（错误注入）")
    R2 = copy.deepcopy(Rs)
    a3 = R2[12]["attempts"]; assert R2[12]["reader"] == 13
    last = [x for x in a3 if x["round"] == 3 and "completed" in x][0]
    l1, l2 = last["completed"].split("\n"); t2 = l2.split(); t2[3] = {"Y": "N", "N": "Y"}[t2[3]]
    last["completed"] = l1 + "\n" + " ".join(t2)
    alt = analyse(P, R2, verbose=False)
    print("翻转读者 13 第二表复核第 4 题：主要指标", base[1]["main"], "->", alt[1]["main"], "；错误意见改错", len(base[1]["tab"]["W"]["rw"]), "->", len(alt[1]["tab"]["W"]["rw"]),
          "通过" if alt[1]["main"] != base[1]["main"] and len(alt[1]["tab"]["W"]["rw"]) != len(base[1]["tab"]["W"]["rw"]) else "失败")
    P2 = copy.deepcopy(P); P2["keyB"] = ("N" if P2["keyB"][0] == "Y" else "Y") + P2["keyB"][1:]
    try:
        analyse(P2, Rs, verbose=False); print("翻转 keyB 第 1 位：未检出，失败")
    except AssertionError:
        print("翻转 keyB 第 1 位：参考答案校验失败，通过")

main()
