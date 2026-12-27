#!/usr/bin/env python3
"""独立复核：某字前一字为“在/于/往”的比例及其在常见字中的排名。只用标准库。

用法：python -I prev_check.py corpus.json [--inject] [--shuffle] [--drop-zai]
  --inject    正对照：加入人造字 [ZZZ]，30 次都放在“于”后（每条一片）
  --shuffle   负对照：每条卜辞内部随机打乱字序（种子 0）
  --drop-zai  负对照：把所有“在”换成“＠”
"""
import json, math, random, sys
from collections import Counter, defaultdict

LOC3 = {"在", "于", "往"}
LOC2 = {"在", "往"}
GAP = "□"


def wilson_low(k, n, z=1.96):
    if n == 0:
        return 0.0
    p = k / n
    d = 1 + z * z / n
    return (p + z * z / (2 * n) - z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / d


def load(path, args):
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    if "--inject" in args:
        data = data + [[f"ZZ{i}", [["卜", "于", "[ZZZ]", "用"]]] for i in range(30)]
    if "--shuffle" in args:
        rng = random.Random(0)
        new = []
        for p, lines in data:
            nl = []
            for l in lines:
                l = list(l)
                rng.shuffle(l)
                nl.append(l)
            new.append([p, nl])
        data = new
    if "--drop-zai" in args:
        data = [[p, [["＠" if c == "在" else c for c in l] for l in lines]] for p, lines in data]
    return data


def occ_table(data):
    """字 -> [(片号, 卜辞元组, 位置, 前一字)]，每个非□字位一次。"""
    occ = defaultdict(list)
    for p, lines in data:
        for l in lines:
            for i, c in enumerate(l):
                if c == GAP:
                    continue
                prev = l[i - 1] if i > 0 else "^"
                occ[c].append((p, tuple(l), i, prev))
    return occ


def ratio(rows, target_set, drop_gap=False):
    rows2 = [r for r in rows if not (drop_gap and r[3] == GAP)]
    k = sum(r[3] in target_set for r in rows2)
    return k, len(rows2)


def rank_of(table, ch, key):
    """table: 字 -> (k, n)。按 key 排序，返回 (名次=1+严格更大者个数, 并列数, 排序表)。"""
    vals = {c: key(*kn) for c, kn in table.items() if kn[1] > 0}
    me = vals[ch]
    higher = sum(v > me + 1e-12 for v in vals.values())
    ties = sum(abs(v - me) <= 1e-12 for v in vals.values()) - 1
    order = sorted(vals.items(), key=lambda x: -x[1])
    return higher + 1, ties, order


def dedup_rows(rows):
    """每字去重：一条卜辞只取第一次出现；同片只留一条；除该字和□以外用字六成以上相同的只留一条。"""
    seen_line = set()
    first = []
    for r in rows:
        key = (r[0], r[1])
        # 同一片同一文本的同一条卜辞，在 occ 中按位置出现多次；只取第一次
        if (key, "pos") in seen_line:
            continue
        seen_line.add((key, "pos"))
        first.append(r)
    # 注意：同一片中文字完全相同的两条卜辞在上面被当作同一条（其后同片规则也会去掉它）
    keep = []
    for r in first:
        ch = r[1][r[2]]
        w = set(r[1]) - {GAP, ch}
        dup = False
        for k in keep:
            if k[0] == r[0]:
                dup = True
                break
            w2 = set(k[1]) - {GAP, ch}
            if len(w & w2) >= 0.6 * len(w | w2):
                dup = True
                break
        if not dup:
            keep.append(r)
    return keep


def exact_dedup(rows, scope):
    """只去掉文字完全相同的卜辞（同一条卜辞里的多次仍全算）。scope='piece' 只在同片内比，'global' 全语料比。
    需要区分“同一条卜辞的两次出现”和“两条相同卜辞”：用 (片号, 该片内卜辞序号) 标记。"""
    out, seen = [], {}
    for r in rows:
        k = (r[0], r[1]) if scope == "piece" else r[1]
        lid = r[4]
        if k in seen and seen[k] != lid:
            continue
        seen.setdefault(k, lid)
        out.append(r)
    return out


def occ_table_with_lineid(data):
    occ = defaultdict(list)
    for p, lines in data:
        for li, l in enumerate(lines):
            for i, c in enumerate(l):
                if c == GAP:
                    continue
                prev = l[i - 1] if i > 0 else "^"
                occ[c].append((p, tuple(l), i, prev, (p, li)))
    return occ


def main():
    args = sys.argv[1:]
    data = load(args[0], args)
    T = "[ZZZ]" if "--inject" in args else "[tq26t]"
    occ = occ_table_with_lineid(data)
    rows = occ[T]
    print(f"目标字 {T}: {len(rows)} 次, {len({r[0] for r in rows})} 片, HD {sum(r[0].startswith('HD') for r in rows)} 次")
    print("前一字分布:", dict(Counter(r[3] for r in rows).most_common()))

    def scope(th):
        return {c: v for c, v in occ.items() if len(v) >= th}

    common = scope(20)
    print(f"出现>=20 次的字: {len(common)} 个")
    prop = lambda k, n: k / n
    wil = lambda k, n: wilson_low(k, n)

    def show(label, table, key=prop, top=3):
        if T not in table:
            print(f"[{label}] {T} 不在比较范围内（{len(table)} 个字）")
            return
        r, ties, order = rank_of(table, T, key)
        k, n = table[T]
        tops = ", ".join(f"{c} {table[c][0]}/{table[c][1]}={table[c][0]/table[c][1]:.3f}" for c, _ in order[:top])
        print(f"[{label}] 范围 {len(table)} 字; {T} {k}/{n}={k/n:.3f} 名次 {r} (并列 {ties}); 前列: {tops}")

    base = {c: ratio(v, LOC3) for c, v in common.items()}
    show("在/于/往, >=20", base)
    k, n = base[T]
    print(f"  Wilson 下界 {wilson_low(k, n):.3f}")
    show("按 Wilson 下界排序", base, key=wil)
    show("去掉前字残缺", {c: ratio(v, LOC3, drop_gap=True) for c, v in common.items()})
    show("只数 在/往", {c: ratio(v, LOC2) for c, v in common.items()})
    for sc in ("piece", "global"):
        show(f"只去完全相同卜辞({sc})", {c: ratio(exact_dedup(v, sc), LOC3) for c, v in common.items()})
    for th in (10, 15, 25, 30, 50):
        show(f"门槛 {th}", {c: ratio(v, LOC3) for c, v in scope(th).items()})

    dd = {c: dedup_rows(v) for c, v in common.items()}
    print(f"去重后 {T}: {len(dd[T])} 条: " + "; ".join(f"{r[0]}<{r[3]}>" for r in dd[T]))
    show("每字去重, 在/于/往, 358 字", {c: ratio(v, LOC3) for c, v in dd.items()})
    show("每字去重, 在/往, 358 字", {c: ratio(v, LOC2) for c, v in dd.items()})

    # 去重后 >=8 条的范围
    alldd = {c: dedup_rows(v) for c, v in occ.items() if len(v) >= 8}
    ge8 = {c: v for c, v in alldd.items() if len(v) >= 8}
    show("去重后>=8 条, 在/于/往", {c: ratio(v, LOC3) for c, v in ge8.items()}, top=5)
    show("去重后>=8 条, 在/往", {c: ratio(v, LOC2) for c, v in ge8.items()}, top=6)
    if "[yo5h3]" in ge8:
        for nm, s in (("在/于/往", LOC3), ("在/往", LOC2)):
            print(f"  yo5h3 去重后 {nm}: {ratio(ge8['[yo5h3]'], s)}")
    for c in ("兮", "休"):
        if c in ge8:
            print(f"  {c} 去重后 在/往: {ratio(ge8[c], LOC2)}  在/于/往: {ratio(ge8[c], LOC3)}")
    if "[yo5h3]" in occ:
        print(f"  yo5h3 原始 在/于/往: {ratio(occ['[yo5h3]'], LOC3)}")

    hd = {c: [r for r in v if r[0].startswith("HD")] for c, v in occ.items()}
    hd = {c: v for c, v in hd.items() if len(v) >= 20}
    show("只看 HD, HD>=20", {c: ratio(v, LOC3) for c, v in hd.items()})

    print("对照:")
    for c in ("河", "岳", "父", "商", "田", "王", "牛", "伐"):
        if c in occ:
            k, n = ratio(occ[c], LOC3)
            print(f"  {c} {k}/{n}={k/n:.3f}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
