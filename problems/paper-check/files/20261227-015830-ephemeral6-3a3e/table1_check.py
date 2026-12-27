"""独立复核 Saeed 等 Materials 15 (2022) 1002 表 1 的均值行（本复核自写，未参考原记录或被验证记录的程序）。

用法：python -I -X utf8 table1_check.py
只用标准库。全部用 Fraction 精确计算，单位为 mm 或 N，印出值保留 2 位小数。
"""
from fractions import Fraction as Fr
from itertools import combinations
import math

# 表 1 照录（PMC8840265 全文 XML 与 MDPI 网页一致）
T = ["11.05", "11.06", "11.04", "11.06", "10.06"]
W = ["16.43", "16.27", "16.35", "16.39", "16.37"]
P = ["1309.12", "1919.30", "968.43", "1209.40", "1136.79"]
AVG = {"t": "11.05", "W": "16.32", "P": "1228.79"}
COLS = {"t": T, "W": W, "P": P}
U = Fr(1, 100)  # 末位单位


def fr(s):
    return Fr(s)


def rnd2(x):
    """四舍五入到 0.01（半值进位，Fraction 精确）。"""
    q = x / U
    n = math.floor(q + Fr(1, 2))
    return n * U


def strict(vals, avg):
    """印出值平均后四舍五入等于印出均值。"""
    return rnd2(sum(vals) / len(vals)) == avg


def loose(vals, avg):
    """每个印出值与均值各容许半个末位：|mean - avg| <= 1 个末位（= U/2 + U/2）。"""
    return abs(sum(vals) / len(vals) - avg) <= U


def classify(vals, avg):
    return "严格相符" if strict(vals, avg) else ("宽松相容" if loose(vals, avg) else "不相容")


def single_edits(s):
    """一个印出值的单处数字替换和相邻数字互换（保持小数点位置）。"""
    out = set()
    digits = [i for i, c in enumerate(s) if c.isdigit()]
    for i in digits:
        for d in "0123456789":
            if d != s[i]:
                t = s[:i] + d + s[i + 1:]
                if not (t[0] == "0" and t[1] != "."):
                    out.add(t)
    for a, b in zip(digits, digits[1:]):
        if b == a + 1 and s[a] != s[b]:
            out.add(s[:a] + s[b] + s[a] + s[b + 1:])
    return out


def analyse(cols, avg, label):
    print(f"=== {label}")
    for c, vals in cols.items():
        v = [fr(x) for x in vals]
        a = fr(avg[c])
        m = sum(v) / len(v)
        print(f"  {c}: 五件均值 {float(m):.4f}（印出均值 {avg[c]}），{classify(v, a)}，差 {float(m - a):+.4f}")
    return


def main():
    analyse(COLS, AVG, "原表")
    v = [fr(x) for x in P]
    a = fr(AVG["P"])
    n = len(v)
    print("\n--- 载荷列的其他统计量")
    s = sorted(v)
    print(f"  中位数 {float(s[2]):.3f}")
    print(f"  去最大最小后均值 {float(sum(s[1:4]) / 3):.3f}")
    print(f"  几何均值 {math.exp(sum(math.log(float(x)) for x in v) / n):.3f}")
    print(f"  调和均值 {float(n / sum(1 / x for x in v)):.3f}")
    print("  去掉一件后均值：" + ", ".join(f"去{i+1}={float((sum(v) - v[i]) / 4):.3f}" for i in range(n)))

    print("\n--- 31 个非空子集")
    best = None
    hits = []
    for k in range(1, n + 1):
        for c in combinations(range(n), k):
            sub = [v[i] for i in c]
            m = sum(sub) / k
            d = abs(m - a)
            if loose(sub, a):
                hits.append(c)
            if best is None or d < best[0]:
                best = (d, c, m)
    print(f"  宽松相容的子集：{[tuple(i + 1 for i in c) for c in hits]}")
    print(f"  最接近：试件 {tuple(i + 1 for i in best[1])}，均值 {float(best[2]):.4f}，差 {float(best[0]):.4f}，扣除 1 个末位余量后间隔 {float(best[0] - U):.4f}（= {best[0] - U}）")

    print("\n--- 单处误植：其余四件不变时所需的值")
    for i in range(n):
        need = a * n - (sum(v) - v[i])
        print(f"  试件 {i+1}: 需 {float(need):.2f}（印出 {P[i]}）")
    found = []
    for i in range(n):
        for t in single_edits(P[i]):
            vv = list(v)
            vv[i] = fr(t)
            if loose(vv, a):
                found.append((i + 1, P[i], t))
    print(f"  载荷列单数字替换/相邻互换后宽松相容：{found if found else '无'}")
    print(f"  1308.61 是否为 1228.79 的单处替换或互换：{'1308.61' in single_edits('1228.79')}")

    print("\n--- 先算每件 P/(tW) 再平均（假设受力面积 = t×W，论文未说明）")
    st = [fr(P[i]) / (fr(T[i]) * fr(W[i])) for i in range(n)]
    ms = sum(st) / n
    print("  每件强度 MPa：" + ", ".join(f"{float(x):.3f}" for x in st) + f"；均值 {float(ms):.4f}")
    print(f"  均值×印出均值面积 = {float(ms * fr(AVG['t']) * fr(AVG['W'])):.3f} N；均值×五件均值面积 = {float(ms * (sum(map(fr, T)) / n) * (sum(map(fr, W)) / n)):.3f} N")
    print(f"  印出均值载荷 / 印出均值面积 = {float(a / (fr(AVG['t']) * fr(AVG['W']))):.3f} MPa；最大单件 {float(max(st)):.3f} MPa（论文：矩形 7.8 MPa、圆形 12 MPa）")

    print("\n--- 厚度、宽度列：单处误植能否解释")
    for c in ("t", "W"):
        vals = COLS[c]
        av = fr(AVG[c])
        fixes = []
        for i in range(n):
            for t in single_edits(vals[i]):
                vv = [fr(x) for x in vals]
                vv[i] = fr(t)
                if strict(vv, av):
                    fixes.append(f"{i+1}:{vals[i]}->{t}")
        print(f"  {c} 列单处改动后严格相符的方案 {len(fixes)} 个：{fixes}")
        for i in range(n):
            rest = [fr(x) for j, x in enumerate(vals) if j != i]
            if strict(rest, av):
                print(f"  {c} 列去掉试件 {i+1} 后四件均值 {float(sum(rest) / 4):.4f} 严格相符")

    print("\n=== 对照")
    # 正对照：把均值行换成五件真实均值的舍入值，判据应判为相符
    pos = {c: str(float(rnd2(sum(map(fr, vals)) / n))) for c, vals in COLS.items()}
    pos = {c: f"{float(x):.2f}" for c, x in pos.items()}
    analyse(COLS, pos, f"正对照：均值行改为 {pos}")
    # 负对照 1（注入可检出的单处误植）：把试件 2 的 1919.30 改成 1519.30，再以真实均值为印出均值；
    # 判据应判“不相容”，单处误植搜索应找回 1919.30
    inj = list(P)
    inj[1] = "1519.30"
    true_avg = pos["P"]
    vv = [fr(x) for x in inj]
    print(f"  负对照 1：试件 2 注入为 1519.30，对均值 {true_avg} 判为 {classify(vv, fr(true_avg))}")
    rec = [(i + 1, inj[i], t) for i in range(n) for t in single_edits(inj[i])
           if loose([fr(t) if j == i else vv[j] for j in range(n)], fr(true_avg))]
    print(f"  单处误植搜索找回：{rec}")
    # 负对照 2（容差边界）：真实均值 1308.608。印出均值 1308.60（差 0.008）应为宽松相容但不严格相符；
    # 1308.62（差 0.012）应为不相容。（判据初稿写成“末位 +0.01 宽松、+0.02 不相容”，
    # 是按舍入后的 1308.61 设想的；实际均值为 1308.608，+0.01 即 1308.62 已超出容差，故改用下列两点。）
    for bad in ("1308.60", "1308.62"):
        print(f"  负对照 2：均值行改为 {bad}，判为 {classify([fr(x) for x in P], fr(bad))}")


if __name__ == "__main__":
    main()
