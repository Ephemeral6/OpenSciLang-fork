"""独立复算 legacy-bf3218bc7638（Abdallah 等 2024，TIM 的 κ 与 C 联合辨识）。

用法：python -B -E recheck_tim.py（需 numpy、scipy；约 1 分钟）
输入数值全部手抄自原文表 1 与正文（PMC11270828），程序不读取外部文件。
与原记录脚本不同之处：穿透深度从复波数数值求得、f* 用求根得到；单层平板相位用有限差分
解复振幅边值问题，而不是直接套 tanh 公式；另加二元正态抽样检查一阶传播；
对读论文的缩放论断用线法数值解其式 (7) 的问题检验。
"""
import math
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

sys.stdout.reconfigure(encoding="utf-8")
RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond)))
    print(("PASS " if cond else "FAIL ") + name + ((" | " + detail) if detail else ""))


def negctl(name, wrong_claim_holds, detail=""):
    ok = not wrong_claim_holds
    RESULTS.append(("负对照 " + name, ok))
    print(("PASS " if ok else "FAIL ") + "负对照 " + name + ((" | " + detail) if detail else ""))


# 原文表 1（TIM 两行）与正文的相关系数：解析 0.61、0.93；Monte Carlo 0.57、0.93
TABLE = {1: dict(k=4.4, sk=0.40, C=2.3e6, sC=0.08e6, d=140e-6), 2: dict(k=1.2, sk=0.21, C=1.8e6, sC=0.21e6, d=125e-6)}
R_AN = {1: 0.61, 2: 0.93}
R_MC = {1: 0.57, 2: 0.93}
PRINTED = {1: dict(ua=(7.49, 9.73), ue=(5.77, 4.87), alpha=1.913, fs=31.07, dl=(246.8, 7.80)),
           2: dict(ua=(7.91, 21.03), ue=(14.34, 10.52), alpha=0.667, fs=13.58, dl=(145.7, 4.61))}


def lin_unc(x, y, r, sign_err=False):
    """α=κ/C 与 e=sqrt(κC) 的一阶相对不确定度（%），由 Jacobian 与协方差矩阵 J Σ J^T 求得。"""
    cov = np.array([[x * x, r * x * y], [r * x * y, y * y]])
    Ja = np.array([1.0, -1.0 if not sign_err else 1.0])  # d ln α / d ln κ, d ln α / d ln C
    Je = np.array([0.5, 0.5])
    return 100 * math.sqrt(Ja @ cov @ Ja), 100 * math.sqrt(Je @ cov @ Je)


def part1():
    print("== 1 一阶传播（表 1 + 解析 r） ==")
    rng = np.random.default_rng(20261227)
    for s, p in TABLE.items():
        x, y = p["sk"] / p["k"], p["sC"] / p["C"]
        ua, ue = lin_unc(x, y, R_AN[s])
        ua0, ue0 = lin_unc(x, y, 0.0)
        pr = PRINTED[s]
        check(f"样品 {s}: u(α)={pr['ua'][0]}%/{pr['ua'][1]}%，u(e)={pr['ue'][0]}%/{pr['ue'][1]}%（保留 r / 置零）",
              all(abs(a - b) < 0.005 for a, b in zip((ua, ua0, ue, ue0), pr["ua"] + pr["ue"])),
              f"x={x*100:.2f}% y={y*100:.2f}% → u(α)={ua:.2f}/{ua0:.2f} u(e)={ue:.2f}/{ue0:.2f}")
        uam, uem = lin_unc(x, y, R_MC[s])
        print(f"  补充：改用 Monte Carlo r={R_MC[s]} 得 u(α)={uam:.2f}%、u(e)={uem:.2f}%")
        # 二元正态抽样（假设 κ、C 联合正态；原文没有给出联合分布），检查一阶近似
        n = 2_000_000
        z1, z2 = rng.standard_normal(n), rng.standard_normal(n)
        r = R_AN[s]
        kk = p["k"] * (1 + x * z1)
        CC = p["C"] * (1 + y * (r * z1 + math.sqrt(1 - r * r) * z2))
        a_s, e_s = kk / CC, np.sqrt(kk * CC)
        print(f"  补充：二元正态抽样 {n} 次，α 的相对标准差 {a_s.std()/a_s.mean()*100:.2f}%，e 的 {e_s.std()/e_s.mean()*100:.2f}%（κ≤0 的样本 {int((kk<=0).sum())} 个）")
        if s == 2:
            negctl("把 −2rxy 写成 +2rxy 仍得 7.91%", abs(lin_unc(x, y, r, sign_err=True)[0] - 7.91) < 0.005,
                   f"错式得 {lin_unc(x, y, r, sign_err=True)[0]:.2f}%")
    check("样品 2 的 κ、C 相对标准差为 17.5%、11.7%", abs(0.21 / 1.2 * 100 - 17.5) < 0.05 and abs(0.21 / 1.8 * 100 - 11.7) < 0.05)


def depth(alpha, f):
    s = (1 + 1j) * np.sqrt(np.pi * f / alpha)  # 由 iωT = α T'' 得 s^2 = i 2πf/α
    s_chk = np.sqrt(1j * 2 * np.pi * f / alpha)
    assert abs(s - s_chk) < 1e-9 * abs(s)
    return 1.0 / s.real


def part2():
    print("\n== 2 穿透深度与 f* ==")
    for s, p in TABLE.items():
        a = p["k"] / p["C"]
        fs = brentq(lambda f: depth(a, f) - p["d"], 1e-3, 1e6, xtol=1e-12)
        d10, d10k = depth(a, 10) * 1e6, depth(a, 1e4) * 1e6
        pr = PRINTED[s]
        check(f"样品 {s}: α={pr['alpha']} mm²/s、f*={pr['fs']} Hz、δ={pr['dl'][0]}→{pr['dl'][1]} μm",
              abs(a * 1e6 - pr["alpha"]) < 5e-4 and abs(fs - pr["fs"]) < 0.005 and abs(d10 - pr["dl"][0]) < 0.05 and abs(d10k - pr["dl"][1]) < 0.005,
              f"α={a*1e6:.4f} f*={fs:.3f} δ(10Hz)={d10:.2f} δ(10kHz)={d10k:.3f} d/δ(10Hz)={p['d']*1e6/d10:.3f} 厚度加倍 f*={fs/4:.2f}")
        check(f"样品 {s}: 求根所得 f* 等于 α/(πd²)", abs(fs - a / (math.pi * p["d"] ** 2)) < 1e-6 * fs)
        check(f"样品 {s}: 厚度加倍后 f* 低于 10 Hz", fs / 4 < 10)
        if s == 1:
            negctl("用 δ=sqrt(α/f)（漏掉 π）仍得 31.07 Hz", abs(a / p["d"] ** 2 - 31.07) < 0.005, f"错式 {a/p['d']**2:.2f} Hz")
    r1 = TABLE[1]["d"] / depth(TABLE[1]["k"] / TABLE[1]["C"], 10)
    r2 = TABLE[2]["d"] / depth(TABLE[2]["k"] / TABLE[2]["C"], 10)
    check("10 Hz 时 d/δ：样品 2 为 0.86、样品 1 为 0.57", abs(r2 - 0.86) < 0.005 and abs(r1 - 0.57) < 0.005, f"{r2:.3f} 对 {r1:.3f}")


def slab_fd(k, C, d, f, N=4000, flux_sign=+1):
    """有限差分：iωC T = k T''，T(d)=0，正面输入热流 q=1（-k T'(0) = q）。返回 T(0)/q。"""
    w = 2 * np.pi * f
    h = d / N
    n = N  # 未知量 T_0..T_{N-1}，T_N = 0
    lam = 1j * w * C * h * h / k
    main = np.full(n, -2 - lam, dtype=complex)
    low = np.ones(n - 1, dtype=complex)
    up = np.ones(n - 1, dtype=complex)
    # 正面：虚拟点法，-k (T_1 - T_{-1})/(2h) = q → T_{-1} = T_1 + 2hq/k
    up[0] = 2
    b = np.zeros(n, dtype=complex)
    b[0] = -2 * h * flux_sign / k
    from scipy.sparse import diags
    from scipy.sparse.linalg import spsolve
    T = spsolve(diags([low, main, up], [-1, 0, 1], format="csc"), b)
    return T[0]


def part3():
    print("\n== 3 单层平板相位反例 ==")
    p = TABLE[2]
    k, C, d = p["k"], p["C"], p["d"]
    exp = (-24.82, -23.01, -26.68, -24.82)
    got = []
    for (u, v) in ((1, 1), (1.1, 1), (1, 1.1), (1.1, 1.1)):
        Zfd = slab_fd(k * u, C * v, d, 10.0)
        s = (1 + 1j) * math.sqrt(math.pi * 10 * C * v / (k * u))
        Zan = np.tanh(s * d) / (k * u * s)
        got.append(math.degrees(np.angle(Zfd)))
        check(f"κ×{u}, C×{v}：差分解与 tanh(sd)/(κs) 相符", abs(Zfd / Zan - 1) < 1e-5, f"差分相位 {got[-1]:.4f}°，解析 {math.degrees(np.angle(Zan)):.4f}°")
    check("10 Hz 相位依次为 −24.82°、−23.01°、−26.68°、−24.82°", all(abs(a - b) < 0.005 for a, b in zip(got, exp)), str([round(g, 3) for g in got]))
    for f in (10, 13.58, 100, 1000, 1e4):
        z1 = slab_fd(k, C, d, f, N=20000 if f >= 1000 else 4000)
        z2 = slab_fd(2 * k, 2 * C, d, f, N=20000 if f >= 1000 else 4000)
        check(f"f={f:g} Hz：κ、C 同乘 2 时 Z 减半、相位不变", abs(2 * z2 / z1 - 1) < 1e-9, f"相位 {math.degrees(np.angle(z1)):.3f}°")
    negctl("正面热流符号取反后相位仍为 −24.82°", abs(math.degrees(np.angle(slab_fd(k, C, d, 10.0, flux_sign=-1))) - (-24.82)) < 0.005)
    negctl("只改 κ（×2）时相位不变", abs(math.degrees(np.angle(slab_fd(2 * k, C, d, 10.0))) - got[0]) < 0.005)


def part4():
    print("\n== 4 对读：Sharahy & Sawlan 式 (7) 的缩放 ==")
    # (100+T) T_t = ((3+T) T_x)_x，T(0,t)=14+2t，T(1,t)=14，T(x,0)=14；线法，守恒形式
    def run(cs, ks, tend=2.0, N=200):
        x = np.linspace(0, 1, N + 1)
        h = x[1] - x[0]

        def rhs(t, Ti):
            T = np.concatenate(([14 + 2 * t], Ti, [14.0]))
            Km = ks * (3 + 0.5 * (T[1:] + T[:-1]))
            flux = Km * (T[1:] - T[:-1]) / h
            return (flux[1:] - flux[:-1]) / h / (cs * (100 + Ti))
        sol = solve_ivp(rhs, (0, tend), np.full(N - 1, 14.0), method="BDF", rtol=1e-10, atol=1e-12, t_eval=[0.5, 1.0, 2.0])
        Tf = sol.y
        T_end = np.concatenate(([14 + 2 * tend], Tf[:, -1], [14.0]))
        QL = -ks * (3 + T_end[0]) * (-3 * T_end[0] + 4 * T_end[1] - T_end[2]) / (2 * h)
        QR = ks * (3 + T_end[-1]) * (3 * T_end[-1] - 4 * T_end[-2] + T_end[-3]) / (2 * h)
        return Tf, QL, QR
    T1, QL1, QR1 = run(1, 1)
    T2, QL2, QR2 = run(2, 2)
    T3, _, _ = run(1, 2)
    check("C、K 同乘 2：温度场不变（相对差 <1e-7）", np.max(np.abs(T1 - T2)) / 14 < 1e-7, f"最大差 {np.max(np.abs(T1-T2)):.2e}")
    check("C、K 同乘 2：边界热流 Q_L、Q_R 加倍", abs(QL2 / QL1 - 2) < 1e-6 and abs(QR2 / QR1 - 2) < 1e-6, f"t=2 时 Q_L {QL1:.4f}→{QL2:.4f}，Q_R {QR1:.4f}→{QR2:.4f}")
    negctl("只把 K 乘 2 时温度场不变", np.max(np.abs(T1 - T3)) / 14 < 1e-7, f"最大差 {np.max(np.abs(T1-T3)):.3f}")


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
    print(f"\n合计 {sum(o for _, o in RESULTS)}/{len(RESULTS)} 项通过")
