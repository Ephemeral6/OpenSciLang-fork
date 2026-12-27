"""独立复核 GAIA（Tsesmelis 等 2024, Atmosphere 15:1465）表 3 的一阶 Sobol 指数。

只用 Python 3 标准库：解析方差分解、自写 Saltelli (2010) 一阶估计量、定义域最小值和错误注入。
用法：python gaia_check.py
"""
import math
import random

B = {"T": 0.0756187, "RH": -0.0524219, "Ra": 0.112095}  # 表 2 / 式 (7)
C0 = 1.3239
T_LO, T_HI = 1.63, 46.97
TABLE3 = {"T": 0.147, "RH": 0.715, "Ra": 0.138}


def ra(lat_deg, doy, deg_bug=False):
    """FAO-56 式 21–25（Allen 等 1998），MJ m-2 d-1；365 天年。"""
    phi = lat_deg if deg_bug else math.radians(lat_deg)
    dr = 1 + 0.033 * math.cos(2 * math.pi * doy / 365)
    dec = 0.409 * math.sin(2 * math.pi * doy / 365 - 1.39)
    arg = max(-1.0, min(1.0, -math.tan(phi) * math.tan(dec)))
    ws = math.acos(arg)
    return 24 * 60 / math.pi * 0.0820 * dr * (ws * math.sin(phi) * math.sin(dec) + math.cos(phi) * math.cos(dec) * math.sin(ws))


def gaia(t, rh, r, b=B):
    return C0 + b["T"] * t + b["RH"] * rh + b["Ra"] * r


def ra_grid(deg_bug=False, nlat=801, doys=range(1, 366)):
    # 纬度 33–41° 等距 0.01°，日序 1–365：近似“纬度、日序独立均匀”下 Ra 的分布
    return [ra(33 + 8 * i / (nlat - 1), d, deg_bug) for i in range(nlat) for d in doys]


def mean_var(xs):
    m = sum(xs) / len(xs)
    return m, sum((x - m) ** 2 for x in xs) / len(xs)


def analytic(var_t, var_rh, var_ra, b=B):
    v = {"T": b["T"] ** 2 * var_t, "RH": b["RH"] ** 2 * var_rh, "Ra": b["Ra"] ** 2 * var_ra}
    s = sum(v.values())
    return {k: x / s for k, x in v.items()}


def fmt(d):
    return "(" + ", ".join(f"{d[k]:.3f}" for k in ("T", "RH", "Ra")) + ")"


def saltelli_mc(n, seed, draw, f):
    rng = random.Random(seed)
    A = [draw(rng) for _ in range(n)]
    Bm = [draw(rng) for _ in range(n)]
    fA = [f(*a) for a in A]
    fB = [f(*x) for x in Bm]
    mu = sum(fA + fB) / (2 * n)
    V = sum((y - mu) ** 2 for y in fA + fB) / (2 * n)
    out = {}
    for i, k in enumerate(("T", "RH", "Ra")):
        fABi = [f(*[(x[j] if j == i else a[j]) for j in range(3)]) for a, x in zip(A, Bm)]
        out[k] = sum(yb * (yab - ya) for ya, yb, yab in zip(fA, fB, fABi)) / n / V
    return out


def main():
    # 正对照：FAO-56 Example 8，20°S、9 月 3 日（日序 246），Ra = 32.2
    r8 = ra(-20, 246)
    print(f"FAO-56 Example 8: Ra = {r8:.2f}（应为 32.2）")
    assert round(r8, 1) == 32.2
    print(f"负对照 纬度未转弧度: Example 8 Ra = {ra(-20, 246, deg_bug=True):.2f}")

    var_t = (T_HI - T_LO) ** 2 / 12
    var_rh = 100 ** 2 / 12
    g = ra_grid()
    m_ra, var_ra_grid = mean_var(g)
    lo, hi = min(g), max(g)
    var_ra_unif = (hi - lo) ** 2 / 12
    print(f"\nRa 网格（33–41°N × 日序 1–365）：min {lo:.2f} max {hi:.2f} 均值 {m_ra:.2f} 方差 {var_ra_grid:.3f}")
    s_grid = analytic(var_t, var_rh, var_ra_grid)
    s_unif = analytic(var_t, var_rh, var_ra_unif)
    print("解析 S1，Ra 由纬度×日序：", fmt(s_grid))
    print("解析 S1，Ra 在上下限间均匀：", fmt(s_unif))
    print("表 3：", fmt(TABLE3), " 和 =", round(sum(TABLE3.values()), 3))
    ratio = B["T"] ** 2 * var_t / (B["RH"] ** 2 * var_rh)
    print(f"S_T/S_RH 按区间 = {ratio:.3f}；表 3 = {TABLE3['T'] / TABLE3['RH']:.3f}")

    # 由表 3 反推：保持 RH~U(0,100)，所需 T 与 Ra 的标准差
    vrh = B["RH"] ** 2 * var_rh
    vf = vrh / TABLE3["RH"]
    sd_t = math.sqrt(TABLE3["T"] * vf) / abs(B["T"])
    sd_ra = math.sqrt(TABLE3["Ra"] * vf) / abs(B["Ra"])
    print(f"反推：RH~U(0,100) 时需 sd_T = {sd_t:.2f} °C（区间给出 {math.sqrt(var_t):.2f}），"
          f"等效均匀宽度 {sd_t * math.sqrt(12):.1f} °C；需 sd_Ra = {sd_ra:.2f}（网格给出 {math.sqrt(var_ra_grid):.2f}）")

    # 自写 Saltelli 估计（两个种子）
    def draw(rng):
        return [rng.uniform(T_LO, T_HI), rng.uniform(0, 100), ra(rng.uniform(33, 41), rng.uniform(1, 365))]
    for seed in (11, 12):
        print(f"MC Saltelli n=100000 seed={seed}:", fmt(saltelli_mc(100000, seed, draw, gaia)))

    # 定义域：同一输入盒内的最小值；4–9 月阈值
    print(f"\n输入盒最小 ETo = {gaia(T_LO, 100, lo):.2f} mm/d（T={T_LO}, RH=100, Ra={lo:.2f}）")
    r_sep30 = ra(41, 273)
    rh_thr = (C0 + B["T"] * 10 + B["Ra"] * r_sep30) / -B["RH"]
    print(f"41°N 日序 273：Ra = {r_sep30:.2f}；T = 10 °C 时 RH 阈值 = {rh_thr:.4f}%")
    gs = min(ra(33 + 8 * i / 800, d) for i in range(801) for d in range(91, 274))
    print(f"4–9 月（日序 91–273）Ra 最小 = {gs:.2f}")

    # 错误注入
    print("\n错误注入：")
    bneg = dict(B, RH=-B["RH"])
    print("  RH 系数符号反转:", fmt(analytic(var_t, var_rh, var_ra_grid, bneg)), "（方差只依赖 b²，应不变）")
    print("  RH 当作 0–1 分数:", fmt(analytic(var_t, 1 / 12, var_ra_grid)))
    _, vbug = mean_var(ra_grid(deg_bug=True))
    print("  纬度未转弧度:", fmt(analytic(var_t, var_rh, vbug)))
    print("  T 区间误为 1.63–33:", fmt(analytic((33 - T_LO) ** 2 / 12, var_rh, var_ra_grid)),
          f" S_T/S_RH = {B['T']**2*(33-T_LO)**2/12/(B['RH']**2*var_rh):.3f}")


if __name__ == "__main__":
    main()
