"""独立复算 Guo, Li, Gao, Sensors 2022, 22(16), 6238 表 1、表 2 与式 (1)、(5)–(7)。
表值从 Europe PMC 开放获取 XML（PMC9415464）转录；t 由 ms 换为 μs。"""
from fractions import Fraction as F
from itertools import product
import sys

ROWS = [  # T °C, RH %, t ms, STD μs, f m/s
    ("36.9", "46.7", "1.1300", "0.58", "354.1973"),
    ("37.3", "57.4", "1.1252", "0.71", "354.8442"),
    ("37.8", "67.3", "1.1197", "0.24", "355.5507"),
    ("37.7", "77.4", "1.1158", "0.26", "355.8598"),
    ("37.8", "81.3", "1.1145", "0.76", "356.0786"),
]
T = [F(r[0]) for r in ROWS]
t = [F(r[2]) * 1000 for r in ROWS]          # μs
f = [F(r[4]) for r in ROWS]
x = [F(10**6) / v for v in f]                 # μs/m
TAB2_L, TAB2_TAU = F("1.0570"), F("-1853.9")  # m, μs

def ols(idx, tt=t, xx=x, L=None):
    n = len(idx)
    X = sum(xx[i] for i in idx) / n
    Y = sum(tt[i] for i in idx) / n
    if L is None:
        L = sum((xx[i] - X) * (tt[i] - Y) for i in idx) / sum((xx[i] - X) ** 2 for i in idx)
    return L, Y - L * X

def holdout(tt=t, xx=x, train=(0, 1, 3), test=(2, 4), L=None):
    Lh, b = ols(train, tt, xx, L)
    pred = [Lh * xx[i] + b for i in test]
    return Lh, b, pred[0] - pred[1], [p - tt[i] for p, i in zip(pred, test)]

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    # 正对照 1：全部 5 行拟合应接近表 2 的 L^、τ^（表 2 为四位小数）
    L5, b5 = ols(range(5))
    print("全 5 行 OLS：L=%.6f m, τ=%.3f μs；表2：1.0570 m, -1853.9 μs" % (float(L5), float(b5)))
    # 显示精度：t 末位 0.1 μs（±0.05），f 末位 1e-4 m/s（±5e-5）。L 关于 t 线性，求 t 半格内的 L 范围
    n = 5; X = sum(x) / n; Sxx = sum((xi - X) ** 2 for xi in x)
    w = [(xi - X) / Sxx for xi in x]
    Lspan = F("0.05") * sum(abs(wi) for wi in w)
    print("仅 t 在 ±0.05 μs 内变化时 L 可达 [%.4f, %.4f] m；表2 1.0570 %s 此范围" % (float(L5 - Lspan), float(L5 + Lspan), "在" if abs(TAB2_L - L5) <= Lspan else "不在"))
    # 反推：取 L=1.0570、τ=-1853.9 时各行预测 t 与表1之差
    print("按表2参数回代各行 t 残差 (μs):", [round(float(TAB2_L * xi + TAB2_TAU - ti), 3) for xi, ti in zip(x, t)])
    # 原记录给出的合成十次均值（非原始数据）能否同时落在表1显示精度内并重现表2参数
    syn = [F(v) for v in ("1130.00", "1125.15", "1119.65", "1115.80", "1114.45")]
    assert all(abs(a - b) <= F("0.05") for a, b in zip(syn, t))
    Ls, bs = ols(range(5), tt=syn)
    print("原记录合成均值重拟合：L=%.7f m, τ=%.5f μs；四舍五入到表2精度为 %.4f m, %.4f ms" % (float(Ls), float(bs), float(Ls), float(bs) / 1000))
    # 式(1) 正对照：c = L/(t-τ)
    c = [float(TAB2_L / ((ti - TAB2_TAU) / 10**6)) for ti in t]
    print("式(1) 用表2参数算得声速 (m/s):", [round(v, 3) for v in c])

    # 留出检验：同为 37.8 °C 的第 3、5 行
    assert T[2] == T[4] == F("37.8")
    dt_obs = t[2] - t[4]
    dx = x[2] - x[4]
    print("第3行−第5行：观测 Δt=%.1f μs，Δx=%.6f μs/m，反推 L=%.6f m" % (float(dt_obs), float(dx), float(dt_obs / dx)))
    L2, b2, d2, r2 = holdout()
    L0, b0, d0, r0 = holdout(L=F("0.4"))
    print("两参数（训练 1,2,4 行）：L=%.6f m, b=%.4f μs, 预测 Δt=%.4f μs, 残差 %+.4f %+.4f" % (float(L2), float(b2), float(d2), float(r2[0]), float(r2[1])))
    print("固定 0.4 m：b=%.4f μs, 预测 Δt=%.4f μs, 残差 %+.4f %+.4f" % (float(b0), float(d0), float(r0[0]), float(r0[1])))
    print("0.4 m 解释留出差还缺 %.6f μs" % float(dt_obs - F("0.4") * dx))

    # 显示精度下的稳健性：t 各 ±0.05 μs、f 各 ±5e-5 m/s，枚举 5 行 × 角点（2^10=1024 组）
    lo2 = hi2 = lo0 = hi0 = None
    for st in product((-1, 1), repeat=5):
        for sf in product((-1, 1), repeat=5):
            tt = [ti + F("0.05") * s for ti, s in zip(t, st)]
            xx = [F(10**6) / (fi + F("0.00005") * s) for fi, s in zip(f, sf)]
            d_2 = holdout(tt, xx)[2]; d_0 = holdout(tt, xx, L=F("0.4"))[2]
            lo2 = d_2 if lo2 is None else min(lo2, d_2); hi2 = d_2 if hi2 is None else max(hi2, d_2)
            lo0 = d_0 if lo0 is None else min(lo0, d_0); hi0 = d_0 if hi0 is None else max(hi0, d_0)
    print("角点枚举：两参数预测 Δt ∈ [%.3f, %.3f]，固定 0.4 m ∈ [%.3f, %.3f]，观测允许 [5.1, 5.3] μs" % tuple(map(float, (lo2, hi2, lo0, hi0))))

    # ---------- 负对照 ----------
    neg = 0
    # 1) 把 1/f 用 f 代替（设计矩阵错误），留出预测应明显不同
    Lb, bb = ols((0, 1, 3), xx=f); bad = (Lb * f[2] + bb) - (Lb * f[4] + bb)
    print("负对照1 设计矩阵用 f 而非 1/f：Δt=%.4f μs（≠4.5228）" % float(bad)); neg += abs(bad - d2) > F("0.01")
    # 2) 单位错：t 用 ms 而非 μs，截距与 L 不再落在物理量级
    tms = [ti / 1000 for ti in t]; Lm, bm = ols(range(5), tt=tms)
    print("负对照2 t 误用 ms：L=%.6f（≠1.0555）" % float(Lm)); neg += abs(Lm - L5) > F("0.01")
    # 3) 训练集误含留出行 3：会泄漏答案，预测差改变
    L3, b3, d3, _ = holdout(train=(0, 1, 2, 3))
    print("负对照3 训练集混入第3行：Δt=%.4f μs（≠4.5228）" % float(d3)); neg += abs(d3 - d2) > F("0.01")
    # 4) 转录错误：第5行 t 写成 1.1154 ms
    tt = list(t); tt[4] = F("1115.4")
    d4 = tt[2] - tt[4]
    print("负对照4 第5行 t 误为 1.1154 ms：观测 Δt=%.1f μs（≠5.2）" % float(d4)); neg += d4 != F("5.2")
    assert neg == 4
    print("负对照 4/4 被检出")

    # 断言与原记录数值的比较（独立计算之后才做）
    assert abs(float(d2) - 4.5228) < 5e-5 and abs(float(d0) - 1.6679) < 5e-5
    assert abs(float(L2) - 1.084686) < 5e-7 and abs(float(L5) - 1.055544) < 5e-7
    print("与原记录 4.5228 / 1.6679 μs、L=1.084686 / 1.055544 m 一致")

if __name__ == "__main__":
    sys.exit(main())
