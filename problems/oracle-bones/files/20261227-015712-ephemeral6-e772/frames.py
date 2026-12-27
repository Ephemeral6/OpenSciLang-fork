"""2lep3 的句法位置统计。在仓库根目录运行：python3 frames.py 输出.json
只用 Python 标准库，读 problems/oracle-bones/data/corpus.json。
框架（动手前定，见 criteria.md）：
  CMD  受令：前一字为“令”“乎”，或“叀 X 令”（前一字“叀”且后一字“令”）
  AGT  施事：后一字为“叶”“以”“率”，或后两字为“弗其”“弗翦”“其翦”
  PLC  处所：前一字为“于”“在”“自”
NAME = CMD 或 AGT。每个字每片只计一次（任一条满足即算该片满足），另给按出现次数计的结果。
"""
import sys, json, random
from collections import Counter, defaultdict

DATA = "problems/oracle-bones/data/corpus.json"


def st(p):
    if p.startswith("HD"):
        return "HD"
    n = int(p[1:])
    for hi, s in ((19753, "P1"), (22536, "P1附"), (26878, "P2"), (31968, "P3"), (35342, "P4"), (39476, "P5")):
        if n <= hi:
            return s


def frames(line, i):
    g = lambda j: line[j] if 0 <= j < len(line) else ""
    prev, nxt, nxt2 = g(i - 1), g(i + 1), g(i + 1) + g(i + 2)
    cmd = prev in ("令", "乎") or (prev == "叀" and nxt == "令")
    agt = nxt in ("叶", "以", "率") or nxt2 in ("弗其", "弗翦", "其翦")
    plc = prev in ("于", "在", "自")
    return dict(CMD=cmd, AGT=agt, NAME=cmd or agt, PLC=plc)


def occurrences(corpus):
    occ = defaultdict(list)  # 字 -> [(片, 条, 位置)]
    for p, lines in corpus:
        for line in lines:
            for i, ch in enumerate(line):
                if ch != "□":
                    occ[ch].append((p, line, i))
    return occ


def rates(rows):
    """按片：一片中任一次满足即计 1。返回 {框架: (满足片数, 片数)} 与按次数的比例。"""
    by_piece = defaultdict(lambda: Counter())
    occ_c = Counter()
    for p, line, i in rows:
        f = frames(line, i)
        for k, v in f.items():
            if v:
                by_piece[p][k] = 1
                occ_c[k] += 1
        by_piece[p]["_"] = 1
    n = len(by_piece)
    return {k: (sum(c[k] for c in by_piece.values()), n) for k in ("CMD", "AGT", "NAME", "PLC")}, {k: occ_c[k] / len(rows) for k in ("CMD", "AGT", "NAME", "PLC")}


def main():
    corpus = json.load(open(DATA, encoding="utf-8"))
    occ = occurrences(corpus)
    big = {c: r for c, r in occ.items() if len({p for p, _, _ in r}) >= 20}
    table = {}
    for c, r in big.items():
        pc, oc = rates(r)
        table[c] = dict(pieces=pc["NAME"][1], name=pc["NAME"][0] / pc["NAME"][1], cmd=pc["CMD"][0] / pc["CMD"][1],
                        agt=pc["AGT"][0] / pc["AGT"][1], plc=pc["PLC"][0] / pc["PLC"][1], name_occ=oc["NAME"])
    order = sorted(table, key=lambda c: -table[c]["name"])
    rank = {c: k + 1 for k, c in enumerate(order)}
    out = dict(n_chars=len(table), top25=[(c, round(table[c]["name"], 3), table[c]["pieces"]) for c in order[:25]])
    target = "[2lep3]"
    out["target"] = dict(table[target], rank=rank[target])
    controls = ["雀", "戉", "畢", "沚", "臿", "羌", "商", "王", "牛", "雨"]
    out["controls"] = {c: dict(table[c], rank=rank[c]) for c in controls if c in table}
    names = [table[c]["name"] for c in table]
    out["median_name"] = sorted(names)[len(names) // 2]
    # 逐层
    layers = defaultdict(list)
    for row in occ[target]:
        layers[st(row[0])].append(row)
    out["by_stratum"] = {}
    for s, rows in layers.items():
        pc, _ = rates(rows)
        out["by_stratum"][s] = {k: list(v) for k, v in pc.items()}
    # 逐次列出框架
    out["rows"] = [[p, "".join(line), st(p), [k for k, v in frames(line, i).items() if v]] for p, line, i in occ[target]]
    # 阴性对照：伪字。随机抽 66 片、每片一个可辨认的字位（全语料任意字），算 NAME 比例；重复 1000 次
    rng = random.Random("L04-pseudo")
    allpos = [(p, line, i) for p, lines in corpus for line in lines for i, ch in enumerate(line) if ch != "□"]
    pieces_all = sorted({p for p, _, _ in allpos})
    by_p = defaultdict(list)
    for row in allpos:
        by_p[row[0]].append(row)
    sims = []
    for _ in range(1000):
        ps = rng.sample(pieces_all, 66)
        rows = [rng.choice(by_p[p]) for p in ps]
        sims.append(rates(rows)[0]["NAME"][0] / 66)
    sims.sort()
    out["pseudo_name_rate"] = dict(mean=sum(sims) / len(sims), q975=sims[974], max=sims[-1])
    # 错误注入：把 2lep3 的 NAME 框架字（令乎叀叶以率弗其翦）在其上下文中替换成“□”后应降到 0
    broken = []
    for p, line, i in occ[target]:
        l2 = ["□" if (abs(j - i) <= 2 and j != i) else ch for j, ch in enumerate(line)]
        broken.append((p, l2, i))
    out["injected_context_erased"] = rates(broken)[0]["NAME"]
    json.dump(out, open(sys.argv[1], "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps({k: out[k] for k in ("n_chars", "target", "median_name", "pseudo_name_rate", "injected_context_erased", "by_stratum")}, ensure_ascii=False, indent=1))
    print("controls", json.dumps(out["controls"], ensure_ascii=False))
    print("top25", out["top25"])


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
