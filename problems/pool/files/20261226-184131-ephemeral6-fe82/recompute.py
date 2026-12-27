"""独立复算 Brewin 等 (2021) Remote Sensing 13:841 表 1，并做逐站剔除检验与错误注入。

用法：python recompute.py KELVIN_CSV [DEGC_CSV]
只用 Python 3 标准库。不带参数时只跑合成数据正对照和刊印值区间检验。
"""
import csv
import statistics
import sys
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F

# 表 1 刊印值：(eps, delta, N)，顺序 全部、黎明前、正午
TABLE1 = {
    "CTD": [("0.06", "-0.01", 62), ("0.06", "-0.05", 31), ("0.07", "0.03", 31)],
    "ISAR": [("0.12", "0.09", 57), ("0.13", "0.13", 28), ("0.10", "0.06", 29)],
    "TidbiT": [("0.05", "-0.01", 30), ("0.04", "-0.04", 16), ("0.07", "0.03", 14)],
    "iButton": [("0.06", "-0.01", 31), ("0.05", "-0.05", 16), ("0.07", "0.04", 15)],
}
COLS = {"CTD": "Ship Underway CTD SST [K]", "ISAR": "ISAR SST [K]",
        "TidbiT": "TidbiT v2 SST [K]", "iButton": "iButton SST [K]"}
FIN = "SMARTFIN SST External [K]"
LAB = {"TidbiT": 0.089, "iButton": 0.292}  # §3.1 实验室偏差


def r2(x):
    return str(Decimal(repr(x)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)).replace("-0.00", "0.00")


def val(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if v <= -998 else v


def load(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def diffs(rows, ref, fin=FIN, keep_missing=False, extra=0.0, lab=None, flip=False):
    """返回 {站号: Smartfin − 参考}，站号 = 行号（从 1 起）。"""
    out = {}
    for i, r in enumerate(rows, 1):
        a, b = r[fin], r[COLS[ref]]
        a = float(a) if keep_missing else val(a)
        b = float(b) if keep_missing else val(b)
        if a is None or b is None:
            continue
        b = b + extra
        if lab and ref in lab:
            b = b + lab[ref]  # 参考列整体偏移实验室偏差（正负两个方向分别测试）
        d = a - b
        out[i] = -d if flip else d
    return out


def groups(rows, rule="time"):
    pre = set()
    for i, r in enumerate(rows, 1):
        if rule == "time":
            if int(r["Start Time [GMT]"].split(":")[0]) < 9:
                pre.add(i)
        elif rule == "par":
            p = val(r["Ship Underway PAR [micro-mol/m^2/S]"])
            if p is not None and p < 50:
                pre.add(i)
    allst = set(range(1, len(rows) + 1))
    return {"all": allst, "pre": pre, "noon": allst - pre}


def stats(d, ids):
    xs = [d[i] for i in sorted(ids) if i in d]
    if not xs:
        return None, None, 0
    return sum(abs(x) for x in xs) / len(xs), sum(xs) / len(xs), len(xs)


def table(rows, g, **kw):
    res = {}
    for ref in TABLE1:
        d = diffs(rows, ref, **kw)
        res[ref] = [stats(d, g[k]) for k in ("all", "pre", "noon")]
    return res


def compare(res):
    bad = []
    for ref, printed in TABLE1.items():
        for k, (pe, pd, pn), (e, dl, n) in zip(("all", "pre", "noon"), printed, res[ref]):
            if n != pn or e is None or r2(e) != pe or r2(dl) != str(Decimal(pd)).replace("-0.00", "0.00"):
                bad.append((ref, k, (pe, pd, pn), (None if e is None else round(e, 4), None if dl is None else round(dl, 4), n)))
    return bad


def synthetic_control():
    # 正对照：已知差值 +1, −1, +3 → eps 5/3, delta 1；剔除第 3 个后 delta 变 0
    d = {1: 1.0, 2: -1.0, 3: 3.0}
    e, m, n = stats(d, {1, 2, 3})
    assert n == 3 and abs(e - 5 / 3) < 1e-12 and abs(m - 1) < 1e-12
    e, m, n = stats(d, {1, 2})
    assert abs(m) < 1e-12
    assert r2(0.025) == "0.03" and r2(-0.005) == "-0.01" and r2(0.0049) == "0.00"
    print("合成正对照：通过")


def printed_interval():
    half = F(1, 200)
    lo = (31 * (F("0.03") - half) - F("1.215")) / 30
    hi = (31 * (F("0.03") + half) - F("1.205")) / 30
    print(f"仅用刊印值：其余 30 个正午站 Smartfin−CTD 均值区间 [{float(lo):.4f}, {float(hi):.4f}] K")
    assert hi < 0


def main():
    synthetic_control()
    printed_interval()
    if len(sys.argv) < 2:
        return
    rows = load(sys.argv[1])
    print("行数", len(rows))
    g = groups(rows, "time")
    gp = groups(rows, "par")
    print("按时间分组：黎明前", len(g["pre"]), "正午", len(g["noon"]))
    print("按 PAR<50 分组：黎明前", len(gp["pre"]), "正午", len(gp["noon"]), "；两规则分组相同：", g["pre"] == gp["pre"])
    starts = sorted({int(r['Start Time [GMT]'].split(':')[0]) for r in rows})
    print("开始时刻（GMT 小时）取值：", starts)

    res = table(rows, g)
    print("\n表 1 复算（eps, delta, N），括号内为刊印值")
    for ref in TABLE1:
        for k, p, (e, dl, n) in zip(("all", "pre", "noon"), TABLE1[ref], res[ref]):
            print(f"  {ref:8s}{k:5s} eps={e:.4f}({p[0]}) delta={dl:+.4f}({p[1]}) N={n}({p[2]})")
    bad = compare(res)
    print("表 1 不符格数：", len(bad), bad)
    print("按 PAR 分组的表 1 不符格数：", len(compare(table(rows, gp))))

    # 15 号站
    r = rows[14]
    d15 = {ref: diffs(rows, ref).get(15) for ref in TABLE1}
    print(f"\n第 15 行：{r['Year-Month-Day']} {r['Start Time [GMT]']}，风速 {r['Wind Speed [m/s]']}，PAR {r['Ship Underway PAR [micro-mol/m^2/S]']}")
    print("  15 号站差值：", {k: (None if v is None else round(v, 4)) for k, v in d15.items()}, "；属正午组：", 15 in g["noon"])
    d16 = diffs(rows, "ISAR").get(16)
    print(f"  16 号站 Smartfin−ISAR = {d16:.4f}，属黎明前组：{16 in g['pre']}，风速 {rows[15]['Wind Speed [m/s]']}")

    # 逐站剔除
    print("\n逐站剔除（leave-one-out）")
    for ref in TABLE1:
        d = diffs(rows, ref)
        for k in ("pre", "noon"):
            ids = [i for i in sorted(g[k]) if i in d]
            xs = [d[i] for i in ids]
            m = sum(xs) / len(xs)
            flips = [i for i in ids if (sum(xs) - d[i]) / (len(xs) - 1) * m < 0]
            npos = sum(x > 0 for x in xs)
            line = f"  {ref:8s}{k:5s} N={len(xs)} 均值={m:+.4f} δ>0 站数={npos} 剔除后变号的站={flips}"
            if k == "noon" and 15 in ids:
                rest = [d[i] for i in ids if i != 15]
                thr = -sum(rest)  # 15 号站差值须超过此值，正午均值才为正
                line += (f"\n            去掉 15 号：均值={sum(rest)/len(rest):+.4f} 中位数={statistics.median(rest):+.4f}"
                         f"；正值门槛={thr:.3f}；15 号实测={d[15]:.3f}；其余最大={max(rest):.3f}")
            print(line)

    # 错误注入（负对照）
    print("\n错误注入：")
    inj = {
        "Internal 传感器": dict(fin="SMARTFIN SST Internal [K]"),
        "CTD +0.01 K": None,
        "−999 当数值": dict(keep_missing=True),
        "符号反转": dict(flip=True),
        "TidbiT/iButton +实验室偏差": dict(lab=LAB),
        "TidbiT/iButton −实验室偏差": dict(lab={k: -v for k, v in LAB.items()}),
    }
    for name, kw in inj.items():
        if kw is None:
            res2 = {ref: [stats(diffs(rows, ref, extra=(0.01 if ref == "CTD" else 0.0)), g[k]) for k in ("all", "pre", "noon")] for ref in TABLE1}
        else:
            try:
                res2 = table(rows, g, **kw)
            except ValueError as e:
                print(f"  {name}: 报错 {e}")
                continue
        print(f"  {name}: 不符格数 {len(compare(res2))}")
    sw = {"all": g["all"], "pre": set(g["pre"]), "noon": set(g["noon"])}
    a, b = min(g["pre"]), 15
    sw["pre"] = (sw["pre"] - {a}) | {b}
    sw["noon"] = (sw["noon"] - {b}) | {a}
    print(f"  交换站 {a}（黎明前）与 15（正午）的分组: 不符格数 {len(compare(table(rows, sw)))}")
    sw2 = {"all": g["all"], "pre": (g["pre"] - {2}) | {3}, "noon": (g["noon"] - {3}) | {2}}
    print(f"  交换站 2 与 3 的分组: 不符格数 {len(compare(table(rows, sw2)))}")

    if len(sys.argv) > 2:
        rc = load(sys.argv[2])
        keymap = {k: v.replace("[K]", "[degC]") for k, v in COLS.items()}
        worst = 0.0
        for ref in TABLE1:
            dk = diffs(rows, ref)
            for i, r in enumerate(rc, 1):
                a, b = val(r.get(FIN.replace("[K]", "[degC]"))), val(r.get(keymap[ref]))
                if a is None or b is None:
                    assert i not in dk, (ref, i)
                    continue
                worst = max(worst, abs((a - b) - dk[i]))
        print(f"\ndegC 文件交叉检查：两文件逐站差值最大偏差 {worst:.2e} K")


if __name__ == "__main__":
    main()
