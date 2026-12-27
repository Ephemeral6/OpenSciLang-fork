"""独立复算 Cheng 等 (Optics 2022, 3, 400-408) 式 (1)-(3) 的相邻谷距。

单位：波长 nm，L 用 mm，双折射用 ppm；1 mm x 1 ppm = 1 nm 光程差。
方法 A：在细网格上取式 (1) T = (1 - cos(2*pi*L*B/lam))/2 的局部极小，再在
         M(lam) = L*B(lam)/lam = 整数 上用二分法细化（不使用闭式解）。
方法 B：精确有理数闭式解，用于对照。
运行：python -B sagnac_check.py
"""
from fractions import Fraction as F
import math

X, L0, B0 = 1500.0, 150.0, 300.0


def make_B(G, L=L0, x=X, b0=B0, sign=1.0):
    return lambda lam: G + sign * (b0 - G) * lam / x


def order(B, L, lam):
    return L * B(lam) / lam


def T(B, L, lam):
    return (1 - math.cos(2 * math.pi * order(B, L, lam))) / 2


def dips(B, L, lo=1250.0, hi=1650.0, step=0.001):
    """方法 A：网格局部极小 + 二分细化，返回 [(波长, 阶次)]。"""
    n = int(round((hi - lo) / step))
    lams = [lo + i * step for i in range(n + 1)]
    ts = [T(B, L, l) for l in lams]
    out = []
    for i in range(1, n):
        if ts[i] <= ts[i - 1] and ts[i] < ts[i + 1] and ts[i] < 0.01:
            m = round(order(B, L, lams[i]))
            a, b = lams[i - 1], lams[i + 1]
            fa = order(B, L, a) - m
            for _ in range(200):
                c = (a + b) / 2
                fc = order(B, L, c) - m
                if (fa > 0) == (fc > 0):
                    a, fa = c, fc
                else:
                    b = c
            out.append(((a + b) / 2, m))
    return out


def gap_numeric(B, L, x=X, side=+1):
    ds = dips(B, L)
    i = min(range(len(ds)), key=lambda k: abs(ds[k][0] - x))
    j = i + side
    return ds[i], ds[j], ds[j][0] - ds[i][0]


def gap_exact(G, L=150, x=1500, b0=300, m=30):
    # M(y) = L*G/y + L*(b0-G)/x = m-1  ->  y = L*G / (m-1 - L*(b0-G)/x)
    G, L, x, b0 = F(G), F(L), F(x), F(b0)
    y = L * G / (m - 1 - L * (b0 - G) / x)
    return y - x


def main():
    printed = {300: 51.72, 310: 50.00, 450: 34.09}
    rational = {300: F(1500, 29), 310: F(50), 450: F(375, 11)}
    ok = True
    print("== 主算例：L=150 mm, x=1500 nm, B0=300 ppm ==")
    print("G   x处阶次  数值间距(nm)      闭式间距        式(3)  局部x^2/(L*Bg)  印出")
    for G in (300, 310, 450):
        B = make_B(G)
        (xa, ma), (ya, mb), g = gap_numeric(B, L0)
        ge = gap_exact(G)
        fsr3 = X ** 2 / (L0 * B(X))
        loc = X ** 2 / (L0 * G)  # 线性族 B_g = B - lam*dB/dlam = G
        # 检查 29 阶与 30 阶谷之间无其他谷
        between = [d for d in dips(B, L0) if xa < d[0] < ya]
        good = (ma == 30 and mb == 29 and not between
                and abs(g - float(rational[G])) < 1e-6
                and round(g, 2) == printed[G] and ge == rational[G]
                and abs(fsr3 - 50) < 1e-9)
        ok &= good
        print(f"{G}  {ma}->{mb}  {g:.9f}  {str(ge):>8}={float(ge):.6f}  {fsr3:.4f}  {loc:.6f}  {printed[G]}  {'OK' if good else 'FAIL'}")

    print("\n== 正对照：无色散 B=300 ppm（与 G=300 相同）应得 x/(m-1) ==")
    g = gap_numeric(lambda l: 300.0, L0)[2]
    print(f"数值 {g:.9f}  x/29 = {1500/29:.9f}  {'OK' if abs(g-1500/29)<1e-6 else 'FAIL'}")
    ok &= abs(g - 1500 / 29) < 1e-6

    print("\n== 正对照：二次色散 B = 300 + 40*(lam/x-1) - 30*(lam/x-1)^2 ppm ==")
    Bq = lambda l: 300 + 40 * (l / X - 1) - 30 * (l / X - 1) ** 2
    (xa, ma), (ya, mb), g = gap_numeric(Bq, L0)
    # 独立求根：L*Bq(y)/y = 29，二分
    a, b = 1501.0, 1640.0
    for _ in range(200):
        c = (a + b) / 2
        if L0 * Bq(c) / c - 29 > 0:
            a = c
        else:
            b = c
    print(f"网格法 {g:.9f}  直接求根 {(a+b)/2 - X:.9f}  式(3) {X**2/(L0*Bq(X)):.4f}")
    ok &= abs(g - ((a + b) / 2 - X)) < 1e-6

    print("\n== 判据 G = B0 + x/L 的扫描（G 从 250 到 600 ppm，步长 0.5）==")
    hits = [G2 / 2 for G2 in range(500, 1201) if gap_exact(F(G2, 2)) == 50]
    print("精确间距等于 50 nm 的 G：", hits, " B0 + x/L =", 300 + 1500 / 150)
    ok &= hits == [310.0]

    print("\n== 负对照（错误注入，均应被检出）==")
    # 1 L 用 cm
    m_bad = order(make_B(300), 15.0, X)
    d1 = abs(m_bad - 30) > 0.5
    print(f"1 L=15（cm 误作 mm）：x 处阶次 {m_bad:.3f}  检出={d1}")
    # 2 斜率反号
    m_bad2 = order(make_B(450, sign=-1.0), L0, X)
    d2 = abs(m_bad2 - 30) > 0.5
    print(f"2 G=450 色散斜率反号：x 处阶次 {m_bad2:.3f}  检出={d2}")
    # 3 取短波侧
    gs = gap_numeric(make_B(450), L0, side=-1)[2]
    d3 = round(-gs, 2) != printed[450]
    print(f"3 G=450 取短波侧 31 阶：间距 {gs:.4f} nm（印出 34.09）  检出={d3}")
    # 4 篡改印出值
    g300 = gap_numeric(make_B(300), L0)[2]
    d4 = round(g300, 2) != 51.00
    print(f"4 把 51.72 改成 51.00：数值 {g300:.4f}  检出={d4}")
    # 5 式(3) 改用 B_g
    d5 = abs(X ** 2 / (L0 * 450) - 50) > 1
    print(f"5 式(3) 用 B_g（G=450）：{X**2/(L0*450):.4f} nm ≠ 50  检出={d5}")
    ok &= all([d1, d2, d3, d4, d5])

    print("\n总判定：", "全部通过" if ok else "存在失败")


if __name__ == "__main__":
    main()
