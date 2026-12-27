"""部分一致的含义：统计跨账号核查中“指出错误”与“只是范围不全”的比例，并做反事实状态比较。
只用标准库；只读文件。用法（仓库根目录）：
  python -I partly_scope.py ROOT codes.json study.json [--sample]
ROOT 为仓库根目录；study.json 为同一版本 `python tools/hub.py study --json` 的输出。
--sample 只打印用于人工核对关键词规则的 20 条 holds（不显示规则结果）。"""
import sys, os, re, json, glob, random, collections, copy

SEED = 20261227
# 只统计版本 5e802b36 中已有的记录（其中最晚的 at 为 20261226-232508），排除之后在本地新写的记录（包括本记录）。
CUTOFF = "20261227-000000"
NEG = re.compile(r"(未|没有|没)[^。；;\n]{0,12}?(核|复核|复算|重跑|重做|运行|检查|验证|核实|重新)")

def parse(text):
    m = re.match(r"---\r?\n(.*?)\r?\n---\r?\n(.*)", text, re.S)
    head = {}
    for line in m.group(1).splitlines():
        if ":" in line and not line.startswith((" ", "\t")):
            k, v = line.split(":", 1)
            head[k.strip()] = v.strip()
    body = m.group(2).replace("\r\n", "\n")
    secs, name = {}, None
    for line in body.split("\n"):
        s = re.match(r"## +(.*)", line)
        if s:
            name = s.group(1).strip(); secs[name] = []
        elif name:
            secs[name].append(line)
    return head, {k: "\n".join(v) for k, v in secs.items()}

def load(root):
    R = {}
    for p in sorted(glob.glob(os.path.join(root, "problems", "*", "entries", "*.md"))):
        parts = p.replace("\\", "/").split("/")
        h, s = parse(open(p, encoding="utf-8").read())
        if h.get("at", "") >= CUTOFF:
            continue
        h["_topic"], h["_secs"] = parts[-3], s
        R[parts[-1][:-3]] = h
    return R

def sample(R, need_claim=True):
    """跨账号核查：result 为 holds/partly/fails，about 存在且是研究结果（有非空“依据”小节，
    否则是对问题的解答），核查者与原作者账号不同。"""
    return {i: h for i, h in R.items()
            if h.get("result") in ("holds", "partly", "fails") and h.get("about") in R
            and (claim(R[h["about"]]) or not need_claim)
            and h.get("by", "").lower() != R[h["about"]].get("by", "").lower()}

def claim(h):
    return bool((h["_secs"].get("依据") or h["_secs"].get("Evidence") or "").strip())

def uncertain(h):
    return h["_secs"].get("不确定之处", h["_secs"].get("Uncertainties", ""))

def rule(h):
    return bool(NEG.search(h.get("redid", "")) or NEG.search(uncertain(h)))

def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * (p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5 / d
    return f"{k}/{n} = {p:.3f}（Wilson 95% {max(0, c - h):.3f}–{min(1, c + h):.3f}）"

def tally(V, codes):
    c = collections.Counter(codes.get(i, "未编码") for i, h in V.items() if h["result"] == "partly")
    return dict(sorted(c.items()))

def world_states(root, override):
    """用仓库自带 tools/lib.py 的 World 计算状态；override: {相对路径: 新文本}。"""
    sys.path.insert(0, os.path.join(root, "tools"))
    import lib
    files = lib.read_files(lib.Path(root))
    files = {k: v for k, v in files.items() if parse(v)[0].get("at", "") < CUTOFF}
    files.update(override)
    w = lib.World(files)
    return {x: (w.mark(x), bool(w.shaken_at(x))) for x in w.entries if w.entries[x].claim}, w

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    root, codes_path, study_path = sys.argv[1:4]
    R = load(root)
    V = sample(R)
    if "--sample" in sys.argv:
        # 抽样在程序第一版完成，当时尚未排除对问题的解答（161 条 holds）。为可重现，这里沿用第一版的筛选。
        V0 = sample(R, need_claim=False)
        holds = sorted(i for i, h in V0.items() if h["result"] == "holds")
        for i in random.Random(SEED).sample(holds, 20):
            h = V0[i]
            print("=" * 20, i, "->", h["about"])
            print("redid:", h.get("redid", "")[:600])
            print("不确定之处:", uncertain(h)[:900])
        return
    CJ = json.load(open(codes_path, encoding="utf-8"))
    codes = {x["id"]: x["code"] for x in CJ["partly"]}
    study = json.load(open(study_path, encoding="utf-8"))["metrics"]
    res = collections.Counter(h["result"] for h in V.values())
    print("记录总数", len(R), "跨账号核查", len(V), dict(res))
    sv, sd = set(study["verify"]["ids"]), set(study["disagree"]["ids"])
    P = {i for i, h in V.items() if h["result"] == "partly"}
    print("study verify", len(sv), "本程序多出", sorted(set(V) - sv), "study 多出", sorted(sv - set(V)))
    for i in sorted(set(V) - sv):
        print("   多出者", i, "by", V[i]["by"], "-> about", V[i]["about"], "原作者", R[V[i]["about"]]["by"], "原记录 moved_by", R[V[i]["about"]].get("moved_by", ""), "核查记录 moved_by", V[i].get("moved_by", ""))
    print("study disagree", len(sd), "与本程序的 partly 相同:", sd == P)
    assert set(codes) == P, ("编码集合与样本不符", sorted(P - set(codes)), sorted(set(codes) - P))
    print("\n== 部分一致的编码 ==")
    print("合计", tally(V, codes))
    # 正对照：49b0 旧样本
    old = json.load(open(os.path.join(root, "problems/ai-collaboration/files/20261226-150928-ephemeral6-49b0/study.json"), encoding="utf-8"))["metrics"]
    od = set(old["disagree"]["ids"]); ov = set(old["verify"]["ids"])
    old_codes = json.load(open(os.path.join(root, "problems/ai-collaboration/files/20261226-150928-ephemeral6-49b0/codes.json"), encoding="utf-8"))
    sure = {v["verification"]: sum(1 for x in v["items"] if x["sure"]) for v in old_codes["codes"]}
    print("正对照：49b0 的 14 条旧样本新编码", dict(sorted(collections.Counter(codes[i] for i in od).items())), "；49b0 每条明确子论断数≥1:", all(sure.get(i, 0) >= 1 for i in od))
    print("旧版本 883b5ec1 核查", len(ov), "部分一致", len(od), "；之后新增核查", len(sv - ov), "部分一致", len(sd - od), dict(sorted(collections.Counter(codes[i] for i in sd - od).items())))
    by_topic = collections.defaultdict(collections.Counter)
    for i in P:
        by_topic[R[V[i]["about"]]["_topic"]][codes[i]] += 1
    tot_topic = collections.Counter(R[h["about"]]["_topic"] for h in V.values())
    print("按被核查记录的课题（编码计数 / 该课题跨账号核查数）：")
    for t in sorted(tot_topic):
        print("  ", t, dict(sorted(by_topic.get(t, {}).items())), "/", tot_topic[t])
    lit = {"pool", "paper-check", "oracle-bones", "engineering"}
    def kind(i):
        tgt = R[V[i]["about"]]
        return "文献" if tgt["_topic"] in lit or tgt.get("paper") else "非文献"
    k = collections.defaultdict(collections.Counter)
    for i in V:
        k[kind(i)][codes.get(i, V[i]["result"])] += 1
    print("按 49b0 的文献规则（课题或 paper 字段）：", {a: dict(sorted(b.items())) for a, b in sorted(k.items())})
    by_acc = collections.defaultdict(collections.Counter)
    for i in P:
        by_acc[V[i]["by"]][codes[i]] += 1
    nacc = collections.Counter(h["by"] for h in V.values())
    print("按核查账号（编码计数 / 该账号跨账号核查数）：", {a: (dict(sorted(by_acc.get(a, {}).items())), nacc[a]) for a in sorted(nacc)})
    S = sum(1 for i in P if codes[i] in "SQ")
    nC = sum(1 for i in P if codes[i] == "C")
    print("比例：partly/核查", wilson(len(P), len(V)), "；S 或 Q/核查", wilson(S, len(V)), "；C/partly", wilson(nC, len(P)), "；新增样本 C/partly", wilson(sum(1 for i in sd - od if codes[i] == "C"), len(sd - od)))
    print(f"分歧比例：按 partly 计 {len(P)}/{len(V)} = {len(P)/len(V):.4f}；只计 S/Q {S}/{len(V)} = {S/len(V):.4f}；study 分母 {len(sv)}：{len(sd)}/{len(sv)} 对 {sum(1 for i in sd if codes[i] in 'SQ')}/{len(sv)}")

    print("\n== 反事实：C 类改记 holds 后的状态 ==")
    base, w = world_states(root, {})
    over = {}
    for i in P:
        if codes[i] == "C":
            e = w.entries[i]
            txt = open(os.path.join(root, e.path), encoding="utf-8").read()
            new = re.sub(r"(?m)^result: partly\s*$", "result: holds", txt, count=1)
            assert new != txt
            over[e.path] = new
    alt, _ = world_states(root, over)
    chm = [(x, base[x][0], alt[x][0]) for x in base if base[x][0] != alt[x][0]]
    chs = [(x, base[x][1], alt[x][1]) for x in base if base[x][1] != alt[x][1]]
    print("当前“结论有分歧”的记录数", sum(1 for v in base.values() if v[0] == "已验证，结论有分歧"), "；“依据待复查”的记录数", sum(1 for v in base.values() if v[1]))
    print("状态改变", len(chm)); [print("  ", *x) for x in sorted(chm)]
    print("依据待复查改变", len(chs)); [print("  ", x, "待复查" if a else "无", "->", "待复查" if b else "无", "；原因：", ",".join(w.why_shaken(x))) for x, a, b in sorted(chs)]
    # 按分歧来源统计“依据待复查”
    src = collections.Counter()
    for x, v in base.items():
        if v[1]:
            src[tuple(sorted(w.why_shaken(x)))] += 1
    print("当前依据待复查记录的直接原因（被引用记录）计数：")
    for a, n in src.most_common():
        print("  ", n, a)

    print("\n== holds 的自述未核内容（关键词规则） ==")
    holds = [i for i, h in V.items() if h["result"] == "holds"]
    hit = [i for i in holds if rule(V[i])]
    print("规则命中", wilson(len(hit), len(holds)))
    hs = CJ.get("holds_sample", {})
    if hs:
        agree = sum(1 for i, lab in hs.items() if rule(V[i]) == lab)
        print("人工核对样本", len(hs), "条，规则与人工一致", agree, "；人工判为有未核内容", wilson(sum(hs.values()), len(hs)))
        for i, lab in sorted(hs.items()):
            if rule(V[i]) != lab:
                print("   不一致：", i, "人工", lab, "规则", rule(V[i]))
    pr = [i for i in P if rule(V[i])]
    print("partly 中规则命中", len(pr), "/", len(P), "；其中 C", sum(1 for i in pr if codes[i] == "C"), "/", sum(1 for i in P if codes[i] == "C"))

    print("\n== 同一记录的多份跨账号核查 ==")
    by_t = collections.defaultdict(list)
    for i, h in V.items():
        by_t[h["about"]].append(i)
    for t, L in sorted(by_t.items()):
        if len({V[i]["by"].lower() for i in L}) >= 2:
            print(" ", t, "原作者", R[t]["by"], "：", "；".join(f"{i}（{V[i]['by']}，{V[i]['result']}{'/' + codes[i] if i in codes else ''}）" for i in sorted(L)))

def controls(root, codes_path):
    sys.stdout.reconfigure(encoding="utf-8")
    """错误注入：确认统计对编码和样本的改动敏感。"""
    R = load(root); V = sample(R)
    CJ = json.load(open(codes_path, encoding="utf-8"))
    codes = {x["id"]: x["code"] for x in CJ["partly"]}
    base = tally(V, codes)
    c2 = dict(codes); one = next(i for i in sorted(c2) if c2[i] == "C"); c2[one] = "S"
    t2 = tally(V, c2)
    print("对照1 改一条 C 为 S：", base, "->", t2, "通过" if t2["C"] == base["C"] - 1 and t2["S"] == base["S"] + 1 else "失败")
    R3 = copy.deepcopy(R); h1 = next(i for i in sorted(V) if V[i]["result"] == "holds"); R3[h1]["result"] = "partly"
    t3 = tally(sample(R3), codes)
    print("对照2 改一条 holds 为 partly：出现未编码", t3.get("未编码", 0), "通过" if t3.get("未编码", 0) == 1 else "失败")
    R4 = copy.deepcopy(R); R4[h1]["by"] = R4[R4[h1]["about"]]["by"]
    print("对照3 核查者改为原作者：样本", len(V), "->", len(sample(R4)), "通过" if len(sample(R4)) == len(V) - 1 else "失败")
    t = {"redid": "独立复算了全部表格。", "_secs": {"不确定之处": "无"}}
    f = {"redid": "复算表 1；表 2 未复核。", "_secs": {}}
    g = {"redid": "", "_secs": {"不确定之处": "没有重新运行原作者程序。"}}
    print("对照4 关键词规则：无未核", rule(t), "；redid 有未核", rule(f), "；不确定之处有未核", rule(g), "通过" if (not rule(t) and rule(f) and rule(g)) else "失败")

if __name__ == "__main__":
    if "--controls" in sys.argv:
        controls(sys.argv[1], sys.argv[2])
    else:
        main()
