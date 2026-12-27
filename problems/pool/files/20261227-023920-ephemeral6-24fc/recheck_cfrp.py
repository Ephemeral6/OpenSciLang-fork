"""独立复算 legacy-be06ff7cb6a8（Polymers 2025, 17(15), 2143，CFRP 筋 ASTM D7205 与 CSA S806 弹性模量）。

用法：python -B -E recheck_cfrp.py table5_6.csv table3_4.csv
两份 CSV 由 MDPI 网页（CC BY 4.0）的表 3–6 逐行解析得到，随附件提供；
另把 D13–25 °C 的五对数值手抄在程序里，与解析结果互相核对。只用标准库。
"""
import csv
import sys
from collections import defaultdict
from fractions import Fraction as F
from statistics import mean, pstdev, stdev

sys.stdout.reconfigure(encoding="utf-8")
RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond)))
    print(("PASS " if cond else "FAIL ") + name + ((" | " + detail) if detail else ""))


def negctl(name, wrong_holds, detail=""):
    RESULTS.append(("负对照 " + name, not wrong_holds))
    print(("PASS " if not wrong_holds else "FAIL ") + "负对照 " + name + ((" | " + detail) if detail else ""))


def dec(s):
    return F(s)  # 精确十进制


def half(s):
    """一位或两位小数的末位半宽。"""
    nd = len(s.split(".")[1]) if "." in s else 0
    return F(1, 2 * 10**nd)


def classify(lo, hi, thr=F(5)):
    if lo > thr:
        return "高于 +5"
    if hi < -thr:
        return "低于 −5"
    if lo >= -thr and hi <= thr:
        return "阈内"
    return "未定"


def main(t56, t34):
    rows = list(csv.DictReader(open(t56, encoding="utf-8")))
    strains = {r["id"]: r for r in csv.DictReader(open(t34, encoding="utf-8"))}
    check("表 5、6 共 70 个试样（与正文“all 70 specimens”一致）", len(rows) == 70 and len(strains) == 70)

    print("\n== 1 D13–25 °C 五对 ==")
    hand = [("111.6", "108.3"), ("97.6", "96.6"), ("127.3", "121.2"), ("72.5", "94.1"), ("117.1", "116.3")]
    parsed = [(r["csa_gpa"], r["astm_gpa"]) for r in rows if r["bar"] == "D13" and r["temp_C"] == "25"]
    check("手抄五对与网页解析结果相同", parsed == hand, str(parsed))
    exp_d = [F(33, 10), F(1), F(61, 10), F(-216, 10), F(8, 10)]
    exp_cls = ["阈内", "阈内", "高于 +5", "低于 −5", "阈内"]
    ds, cls = [], []
    for (c, a) in hand:
        d = dec(c) - dec(a)
        h = half(c) + half(a)
        ds.append(d)
        cls.append(classify(d - h, d + h))
    check("D=CSA−ASTM 为 +3.3、+1.0、+6.1、−21.6、+0.8 GPa，每对半宽 0.1", ds == exp_d and all(half(c) + half(a) == F(1, 10) for c, a in hand),
          ", ".join(f"{float(x):+.1f}" for x in ds))
    check("第 3、4 对整段超出 ±5 且符号相反，其余三对整段在阈内", cls == exp_cls, str(cls))
    m = sum(ds) / 5
    check("有符号均值 −2.08 GPa，末位包络 −2.18 至 −1.98", m == F(-208, 100) and (m - F(1, 10), m + F(1, 10)) == (F(-218, 100), F(-198, 100)), f"{float(m):.2f}")
    negctl("把 72.5 误抄成 75.2 后均值仍为 −2.08", (sum(ds) + F(27, 10)) / 5 == F(-208, 100))
    negctl("把第 4 对写成 ASTM−CSA 后仍判为“低于 −5”", classify(F(216, 10) - F(1, 10), F(216, 10) + F(1, 10)) == "低于 −5")

    print("\n== 2 表内一致性（平均、SD、COV、比值） ==")
    groups = defaultdict(list)
    for r in rows:
        groups[(r["bar"], int(r["temp_C"]))].append(r)
    nmatch = defaultdict(int)
    mism = []
    for key, g in sorted(groups.items()):
        head = g[0]
        for side in ("csa", "astm"):
            v = [float(x[f"{side}_gpa"]) for x in g]
            avg, sdp, sds = mean(v), pstdev(v), stdev(v)
            pa, ps = float(head[f"{side}_avg"]), float(head[f"{side}_sd"])
            ok_avg = abs(avg - pa) <= 0.05 + 1e-9
            ok_p = abs(sdp - ps) <= 0.05 + 1e-9
            ok_s = abs(sds - ps) <= 0.05 + 1e-9
            nmatch["avg"] += ok_avg
            nmatch["pop"] += ok_p
            nmatch["samp"] += ok_s
            if not ok_avg or not ok_p:
                mism.append(f"{key[0]}-{key[1]} {side}: 均值 {avg:.3f}/{pa}，总体 SD {sdp:.3f}、样本 SD {sds:.3f}/{ps}")
        ratio = float(head["csa_avg"]) / float(head["astm_avg"]) * 100
        nmatch["ratio"] += abs(ratio - float(head["ratio_pct"])) <= 0.06
        if abs(ratio - float(head["ratio_pct"])) > 0.06:
            mism.append(f"{key[0]}-{key[1]} 比值 {ratio:.2f}/{head['ratio_pct']}")
    ng = len(groups)
    print(f"  共 {ng} 组 × 2 种方法：均值相符 {nmatch['avg']}，SD 按总体公式相符 {nmatch['pop']}，按样本公式相符 {nmatch['samp']}，CSA/ASTM 比值相符 {nmatch['ratio']}/{ng}")
    for x in mism:
        print("  不符：" + x)
    check("D13–25 °C：CSA 均值 105.2、总体 SD 19.0（样本 SD 为 21.2）；ASTM 107.3、10.6；比值 98.0%",
          round(mean([float(c) for c, _ in hand]), 1) == 105.2 and round(pstdev([float(c) for c, _ in hand]), 1) == 19.0
          and round(stdev([float(c) for c, _ in hand]), 1) == 21.2 and round(pstdev([float(a) for _, a in hand]), 1) == 10.6
          and round(105.2 / 107.3 * 100, 1) == 98.0)
    check("表 5、6 的 SD 列多数按总体标准差（除以 n）计算", nmatch["pop"] > nmatch["samp"], f"总体 {nmatch['pop']} 对样本 {nmatch['samp']}（共 {2*ng}）")

    print("\n== 3 推广到全部 70 对（原记录只查了 5 对） ==")
    tally = defaultdict(list)
    for r in rows:
        d = dec(r["csa_gpa"]) - dec(r["astm_gpa"])
        h = half(r["csa_gpa"]) + half(r["astm_gpa"])
        tally[classify(d - h, d + h)].append((r["id"], float(d)))
    for k in ("高于 +5", "低于 −5", "未定", "阈内"):
        lst = tally[k]
        show = ", ".join(f"{i} {d:+.2f}" for i, d in lst) if k != "阈内" else ""
        print(f"  {k}: {len(lst)} 对 {show}")
    big = max((abs(d), i) for k in tally for i, d in tally[k])
    print(f"  |D| 最大为 {big[0]:.2f} GPa（{big[1]}）")
    check("全部 70 对已分类", sum(len(v) for v in tally.values()) == 70)

    print("\n== 4 ASTM 窗口上限与极限应变 ==")
    eq012 = [i for i, r in strains.items() if r["ult_strain"] == "0.012"]
    lt012 = sorted({(r["bar"], int(r["temp_C"])) for r in strains.values() if F(r["ult_strain"]) < F(12, 1000)})
    print(f"  极限应变恰为 0.012 的试样: {', '.join(sorted(eq012))}")
    print(f"  极限应变 < 0.012 的组: {lt012}")
    check("εu<0.012 只出现在 550、650 °C（与正文 §3.1 一致）", all(t in (550, 650) for _, t in lt012) and len(lt012) == 4, str(lt012))
    check("εu=0.012 时 §2.1（≤）与 §3.1（<）两种写法的上限都等于 0.006", F(12, 1000) / 2 == F(6, 1000))

    print("\n== 5 合成曲线对照 ==")
    pts = [(F(0), F(0)), (F(1, 1000), F(50)), (F(4, 1000), F(200)), (F(6, 1000), F(400)), (F(14, 1000), F(800))]

    def stress_at(e):
        for (e0, s0), (e1, s1) in zip(pts, pts[1:]):
            if e0 <= e <= e1:
                return s0 + (s1 - s0) * (e - e0) / (e1 - e0)
        raise ValueError("超出曲线")

    def strain_at(s):
        for (e0, s0), (e1, s1) in zip(pts, pts[1:]):
            if s0 <= s <= s1 and s1 > s0:
                return e0 + (e1 - e0) * (s - s0) / (s1 - s0)
        raise ValueError("超出曲线")

    peak, eu = pts[-1][1], pts[-1][0]
    s25, s50 = peak / 4, peak / 2
    E_csa = (s50 - s25) / (strain_at(s50) - strain_at(s25)) / 1000  # MPa → GPa
    e_hi = min(F(6, 1000), eu / 2) if eu <= F(12, 1000) else F(6, 1000)
    E_astm = (stress_at(e_hi) - stress_at(F(1, 1000))) / (e_hi - F(1, 1000)) / 1000
    check("分段曲线：CSA 窗口 200→400 MPa（0.004→0.006）得 100 GPa，ASTM 0.001→0.006 得 70 GPa，差 30",
          E_csa == 100 and E_astm == 70, f"CSA {E_csa}，ASTM {E_astm}")
    lin = lambda e: F(800) * e / F(14, 1000)
    E_lin = (lin(F(6, 1000)) - lin(F(1, 1000))) / F(5, 1000) / 1000
    check("正对照 同终点直线：两种窗口都得 400/7 GPa", E_lin == F(400, 7) and F(400 - 200) / F(2, 1000) / 1000 * F(1) != 0 and
          (lin(F(7, 1000)) - lin(F(35, 10000))) / F(35, 10000) / 1000 == F(400, 7), f"{E_lin} = {float(E_lin):.4f}")
    # 补充：ASTM 建议回归，r^2≥0.995；在分段曲线窗口内取 501 个等距点做最小二乘
    xs = [F(1, 1000) + F(5, 1000) * k / 500 for k in range(501)]
    ys = [stress_at(x) for x in xs]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    slope = sxy / sxx / 1000
    r2 = float(sxy * sxy / (sxx * syy))
    print(f"  补充：同一 ASTM 窗口改用最小二乘回归，斜率 {float(slope):.2f} GPa，r² = {r2:.4f}（低于 0.995 的推荐值）")
    check("回归斜率与弦斜率不同、r² 低于 0.995（分段曲线不满足 ASTM 的线性推荐）", abs(float(slope) - 70) > 1 and r2 < 0.995)
    negctl("把 CSA 窗口误设为 0.001→0.006 应变仍得 100 GPa",
           (stress_at(F(6, 1000)) - stress_at(F(1, 1000))) / F(5, 1000) / 1000 == 100)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
    print(f"\n合计 {sum(o for _, o in RESULTS)}/{len(RESULTS)} 项通过")
