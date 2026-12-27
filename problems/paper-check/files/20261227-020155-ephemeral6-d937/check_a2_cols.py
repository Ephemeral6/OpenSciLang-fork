"""检查表 A2 两列 MHz 是否互换（本复核自写，未参考被验证记录或原记录的程序与数据）。

用法：python -I -X utf8 check_a2_cols.py a2.csv
a2.csv 由 parse_a2.py 从 MDPI 网页生成。只用标准库，Fraction 精确计算。
"""
import csv
import random
import statistics
import sys
from collections import defaultdict
from fractions import Fraction as Fr

H = Fr(1, 200)  # 0.005，印数的半个末位
LO, HI = Fr(704), Fr(4032)
TOL = Fr(75, 10000)  # 频段容差 0.0075 MHz（νc±BW/2 由两个半末位误差组合）


def ratio_ok(num, den, r):
    """[num±H]/[den±H] 与 [r±H] 是否相交（num, den > 0）。"""
    lo = (num - H) / (den + H)
    hi = (num + H) / (den - H)
    return not (hi < r - H or lo > r + H)


def band(nc, bw):
    return nc - bw / 2, nc + bw / 2


def band_ok(nc, bw):
    l, h = band(nc, bw)
    return l >= LO - TOL and h <= HI + TOL


def readings(x, y, r):
    return {
        "A": (ratio_ok(y, x, r), band_ok(x, y)),  # νc=x, BW=y, r=y/x
        "B": (ratio_ok(x, y, r), band_ok(y, x)),  # νc=y, BW=x, r=x/y
        "C": (ratio_ok(x, y, r), band_ok(x, y)),  # νc=x, BW=y, r=x/y（比值列为 Vc/BW）
    }


def load(path):
    rows = []
    with open(path, encoding="utf-8") as f:
        for d in csv.DictReader(f):
            rows.append(dict(group=d["group"], number=d["number"], x=Fr(d["x_vc_col"]), y=Fr(d["y_bw_col"]),
                             r=Fr(d["r_ratio_col"]), alpha=d["alpha_app"]))
    return rows


def main():
    rows = load(sys.argv[1])
    print("=== 正对照（图 2 示例）")
    nu5, nu95 = Fr(912), Fr(2184)
    bw, nc = nu95 - nu5, (nu5 + nu95) / 2
    f = round(float(bw / nc), 2)
    print(f"  BW={bw} νc={nc} f={f}")
    rd = readings(bw, nc, Fr(str(f)))
    print(f"  按读法 B 排列 (x,y,r)=({bw},{nc},{f})：读法 B 两项={rd['B']}，读法 A 两项={rd['A']}")
    assert rd["B"] == (True, True) and rd["A"][0] is False

    print("\n=== 组别计数（表 1：MP-ASC 335、MP-broadband 17、IP-ASC 18、IP-broadband 2）")
    g = defaultdict(list)
    for r in rows:
        g[r["group"]].append(r)
    for k, v in g.items():
        print(f"  {k}: {len(v)}")

    print("\n=== 照录核对：MP-ASC 的 α_app 范围（§3.2.2：−4.56 至 1.45）")
    al = [float(r["alpha"].split("±")[0].replace("−", "-").strip()) for r in g["MP-ASC"]]
    print(f"  {min(al):.2f} 至 {max(al):.2f}；均值 {statistics.mean(al):.3f}，样本标准差 {statistics.stdev(al):.3f}（论文单高斯拟合 μ=−1.89, σ=0.75，拟合与矩估计不必相同）")

    print("\n=== 各读法每组 比值相容/频段相容/两项都相容")
    total = defaultdict(lambda: [0, 0, 0])
    both_ab = []
    for k, v in g.items():
        line = []
        for R in "ABC":
            c = [readings(r["x"], r["y"], r["r"])[R] for r in v]
            a, b, ab = sum(t[0] for t in c), sum(t[1] for t in c), sum(t[0] and t[1] for t in c)
            total[R][0] += a; total[R][1] += b; total[R][2] += ab
            line.append(f"{R}: {a}/{b}/{ab}")
        print(f"  {k:13s} n={len(v):3d}  " + "  ".join(line))
    for R in "ABC":
        print(f"  合计 {R}: {total[R][0]}/{total[R][1]}/{total[R][2]} （共 {len(rows)} 行）")
    for r in rows:
        rd = readings(r["x"], r["y"], r["r"])
        if all(rd["A"]) and all(rd["B"]):
            both_ab.append((r["number"], float(r["r"])))
    print(f"  读法 A、B 都两项相容的行：{both_ab}")
    lo_a = sum(1 for r in rows if band(r["x"], r["y"])[0] < LO - TOL)
    hi_a = sum(1 for r in rows if band(r["x"], r["y"])[1] > HI + TOL)
    print(f"  按表头（νc=x, BW=y）L<704 的行 {lo_a}，H>4032 的行 {hi_a}")
    for k, v in g.items():
        ls = [band(r["y"], r["x"]) for r in v]
        print(f"  读法 B {k}: L {float(min(l for l, h in ls)):.3f}–{float(max(l for l, h in ls)):.3f}，H {float(min(h for l, h in ls)):.3f}–{float(max(h for l, h in ls)):.3f}")
    print(f"  图 3 关系 νc > 704 + BW/2：读法 B 满足 {sum(1 for r in rows if r['y'] > 704 + r['x'] / 2)}，按表头满足 {sum(1 for r in rows if r['x'] > 704 + r['y'] / 2)}")

    print("\n=== 新增检验 a：分类方向（§3.1.2：f_BW 较大者为 broadband）")
    asc = [float(r["r"]) for r in rows if r["group"].endswith("ASC")]
    bb = [float(r["r"]) for r in rows if r["group"].endswith("broadband")]
    print(f"  r 列：ASC n={len(asc)} 范围 {min(asc):.2f}–{max(asc):.2f} 中位数 {statistics.median(asc):.3f}；"
          f"broadband n={len(bb)} 范围 {min(bb):.2f}–{max(bb):.2f} 中位数 {statistics.median(bb):.3f}")
    print(f"  broadband 最小 r > ASC 最大 r：{min(bb) > max(asc)}；broadband 最大 r < ASC 最小 r：{max(bb) < min(asc)}")
    n_over = sum(1 for t in asc if t >= min(bb))
    n_above = sum(1 for t in asc if t > max(bb))
    print(f"  ASC 中 r ≥ broadband 最小值 {min(bb):.2f} 的有 {n_over}/{len(asc)} 行，r > broadband 最大值 {max(bb):.2f} 的有 {n_above} 行")
    # 任意阈值 c 把 r ≥ c 判为 broadband、r < c 判为 ASC 时的最少误分行数（两个方向都试）
    cuts = sorted(set(asc + bb)) + [max(asc + bb) + 1]
    best_up = min((sum(1 for t in asc if t >= c) + sum(1 for t in bb if t < c), c) for c in cuts)
    best_dn = min((sum(1 for t in asc if t <= c) + sum(1 for t in bb if t > c), c) for c in cuts)
    print(f"  单一阈值“r 大者为 broadband”最少误分 {best_up[0]} 行（阈值 {best_up[1]:.2f}）；“r 小者为 broadband”（即 f_BW=1/r 时较大者）最少误分 {best_dn[0]} 行（阈值 {best_dn[1]:.2f}）")
    print(f"  中位数方向：broadband {statistics.median(bb):.3f} > ASC {statistics.median(asc):.3f} -> 若 f_BW=r 方向相符；若 f_BW=1/r 方向相反")
    for lab, fn in [("BW=x（读法 B）", lambda r: float(r["x"])), ("νc=y（读法 B）", lambda r: float(r["y"])),
                    ("H=y+x/2（读法 B）", lambda r: float(r["y"] + r["x"] / 2))]:
        va = [fn(r) for r in rows if r["group"].endswith("ASC")]
        vb = [fn(r) for r in rows if r["group"].endswith("broadband")]
        print(f"  {lab}：ASC {min(va):.2f}–{max(va):.2f}，broadband {min(vb):.2f}–{max(vb):.2f}，ASC 中 ≥ broadband 最小值的 {sum(1 for t in va if t >= min(vb))} 行")

    print("\n=== 新增检验 b：IP-ASC 相对带宽偏大（§3.1.5）")
    mp = [float(r["r"]) for r in g["MP-ASC"]]
    ip = [float(r["r"]) for r in g["IP-ASC"]]
    print(f"  r 中位数：MP-ASC {statistics.median(mp):.3f}，IP-ASC {statistics.median(ip):.3f}；IP-ASC 中 r ≥ 1.00 的 {sum(1 for t in ip if t >= 1.0)}/{len(ip)}，MP-ASC {sum(1 for t in mp if t >= 1.0)}/{len(mp)}")
    print(f"  读法 A/B（f=r）：IP 偏大 -> {'符合' if statistics.median(ip) > statistics.median(mp) else '不符合'}；"
          f"读法 C（f=1/r）：IP 中位数 {statistics.median([1/t for t in ip]):.3f} vs MP {statistics.median([1/t for t in mp]):.3f} -> "
          f"{'符合' if statistics.median([1/t for t in ip]) > statistics.median([1/t for t in mp]) else '不符合'}")

    print("\n=== 负对照：随机 10 行再互换 x、y（种子 20261227），读法 B 应检出其中 r≠1.00 的行")
    rng = random.Random(20261227)
    idx = sorted(rng.sample(range(len(rows)), 10))
    inj = [dict(r) for r in rows]
    for i in idx:
        inj[i]["x"], inj[i]["y"] = inj[i]["y"], inj[i]["x"]
    flagged = [i for i, r in enumerate(inj) if not all(readings(r["x"], r["y"], r["r"])["B"])]
    expect = [i for i in idx if rows[i]["r"] != 1]
    print(f"  注入行号（编号）：{[rows[i]['number'] for i in idx]}，其 r：{[float(rows[i]['r']) for i in idx]}")
    print(f"  检出：{[rows[i]['number'] for i in flagged]}；应检出：{[rows[i]['number'] for i in expect]} -> {'通过' if flagged == expect else '未通过'}")


if __name__ == "__main__":
    main()
