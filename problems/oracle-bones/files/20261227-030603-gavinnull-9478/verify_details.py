#!/usr/bin/env python3
"""补充细节：在 verify_frames.py 的函数上查看新增命中、两字单位和门槛敏感性。
用法：python -I verify_details.py corpus.json
"""
import runpy, sys
from collections import defaultdict

sys.argv = [sys.argv[0], sys.argv[1], "NUL" if sys.platform == "win32" else "/dev/null"]
g = runpy.run_path(__file__.replace("verify_details.py", "verify_frames.py"))  # 会先打印主程序的结果
print("=" * 20, "details")
corpus, pick_units, table, rank, frame_at, GAP = (g[k] for k in ("corpus", "pick_units", "table", "rank", "frame_at", "GAP"))
sys.stdout.reconfigure(encoding="utf-8")

optsE = {"bi": True, "wh": True}
uA, uE = pick_units({}), pick_units(optsE)


def unit_pieces(opts, u):
    s = set()
    for piece, lines in corpus:
        for line in lines:
            for i in range(len(line) - 1):
                if (line[i], line[i + 1]) == u and frame_at(line, i, i + 1, opts):
                    s.add(piece)
    return sorted(s)


for u in [("沚", "𪭑"), ("沚", "戓")]:
    print("unit", "".join(u), "A-frame pieces", unit_pieces({}, u), "E-frame pieces", unit_pieces(optsE, u))
print("2lep3 in any unit (A/E):", [u for u in uA | uE if "[2lep3]" in u])

bigA, namedA, _ = table({}, set())
bigB, namedB, _ = table({"bi": True}, set())
bigE, namedE, pofE = table(optsE, uE)


def lines_with(pieces, ch):
    out = []
    for piece, lines in corpus:
        if piece in pieces:
            for line in lines:
                if ch in line:
                    out.append(piece + "「" + "".join(line) + "」")
    return out


print("\n沚 new pieces in B vs A:")
for x in lines_with(namedB["沚"] - namedA["沚"], "沚"):
    print("  ", x)
print("\n2lep3 new pieces in E vs A:")
for x in lines_with(namedE["[2lep3]"] - namedA["[2lep3]"], "[2lep3]"):
    print("  ", x)

# 门槛敏感性：E 下片数 >= 10 时排在 2lep3 前面的字
sub = {c: (len(namedE[c]), len(pofE[c])) for c in pofE if len(pofE[c]) >= 10}
r = sub["[2lep3]"][0] / sub["[2lep3]"][1]
print("\nmin10 E: ahead of 2lep3:", [(c, *v) for c, v in sub.items() if v[0] / v[1] > r])
for cfg, opts, units in [("A", {}, set()), ("B", {"bi": True}, set()), ("C", {}, uA), ("D", {"wh": True}, set())]:
    b, n, p = table(opts, units)
    s = {c: (len(n[c]), len(p[c])) for c in p if len(p[c]) >= 10}
    rr = s["[2lep3]"][0] / s["[2lep3]"][1]
    print(f"min10 {cfg}: rank {rank(s, '[2lep3]')} of {len(s)}; ahead:", [(c, *v) for c, v in s.items() if v[0] / v[1] > rr])
# 边际：E 下与 2lep3 最接近的字
order = sorted(bigE, key=lambda c: -bigE[c][0] / bigE[c][1])[:4]
print("\nE top4:", [(c, *bigE[c]) for c in order])
print("乘 E named pieces:", len(namedE["乘"]))
for x in lines_with(namedE["乘"], "乘")[:40]:
    print("  ", x)

# 去重（课题要求 7）：每片保留一条（该片有 NAME 命中时保留命中的那条），
# 再按 reliability.py 的规则（用字集合六成以上相同视为重复）跨片贪心去重，按保留条数计算 NAME 比例。
from collections import OrderedDict


def name_at_line(line, i, opts, units):
    return g["name_at"](line, i, opts, units)


def dedup_table(opts, units, chars):
    res = {}
    for c in chars:
        per_piece = OrderedDict()
        for piece, lines in corpus:
            for line in lines:
                for i, t in enumerate(line):
                    if t != c:
                        continue
                    hit = name_at_line(line, i, opts, units)
                    w = set(line) - {GAP, c}
                    if piece not in per_piece or (hit and not per_piece[piece][0]):
                        per_piece[piece] = (hit, w)
        kept = []
        for hit, w in per_piece.values():
            if any(len(w & k) >= 0.6 * len(w | k) for _, k in kept):
                continue
            kept.append((hit, w))
        res[c] = (sum(h for h, _ in kept), len(kept))
    return res


chars = list(bigE)
for cfg, opts, units in [("A", {}, set()), ("E", optsE, uE)]:
    d = dedup_table(opts, units, chars)
    order = sorted(d, key=lambda c: -d[c][0] / d[c][1])
    print(f"\ndedup {cfg}: top8", [(c, *d[c], rank(d, c)) for c in order[:8]])
    print("   track", {c: (*d[c], rank(d, c)) for c in ["[2lep3]", "沚", "雀", "畢", "戉", "乘", "望", "般"]})

# criteria.md 对 C 的写法：挑选两字单位时前一字可为“令/乎/比”，但计 NAME 时不加“比”框架
uCb = pick_units({"bi": True})
bCb, nCb, _ = table({}, uCb)
print("\nC' (units picked with 比, NAME frames = A):", len(uCb), "units;", {c: (*bCb[c], rank(bCb, c)) for c in ["[2lep3]", "沚", "雀", "畢", "戉"]})

# 门槛扫描：片数门槛 10–66 时五种配置下 2lep3 的名次
tabs = {k: table(o, u) for k, o, u in [("A", {}, set()), ("B", {"bi": True}, set()), ("C", {}, uA), ("D", {"wh": True}, set()), ("E", optsE, uE)]}
scan = {}
for thr in range(10, 67):
    scan[thr] = [rank({c: (len(n[c]), len(p[c])) for c in p if len(p[c]) >= thr}, "[2lep3]") for _, n, p in tabs.values()]
print("\nthreshold scan (ranks A,B,C,D,E):", {t: scan[t] for t in (10, 15, 19, 20, 30, 40, 66)})
print("thresholds where 2lep3 is first in all five:", min(t for t in scan if max(scan[t]) == 1), "and every threshold 20..66:", all(max(scan[t]) == 1 for t in range(20, 67)))
