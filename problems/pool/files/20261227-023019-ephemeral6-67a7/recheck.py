"""独立复算 legacy-bfd5a06ebd17（零母线电阻并联反例与 kernel/parallel 审计）。

用法：python -B -E recheck.py [原项目文件目录]（需 numpy、scipy、sympy；约 40 秒）
原项目文件目录下应有 kp/（kernel/parallel 的 6 个文件）与 ev/（recheck.json、receipt.json），
取自 Ephemeral6/OpenSciLang 提交 dea53ea70f3f1f57a81ec39327fe5f5a7d858c6b。不给目录则跳过文件审计。

实现与原脚本刻意不同：精确部分用 sympy；NTC 用平衡方程求根与解析雅可比，
不用 RK4；整数与浮点计数用 numpy 向量化；银行家舍入用 Fraction 的内置 round。
"""
import hashlib
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import brentq

RESULTS = []
sys.stdout.reconfigure(encoding="utf-8")


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond)))
    print(("PASS " if cond else "FAIL ") + name + ((" | " + detail) if detail else ""))
    return bool(cond)


def negctl(name, cond_should_fail, detail=""):
    """错误注入：被注入的判断必须为假，程序才算识别出了错误。"""
    ok = not cond_should_fail
    RESULTS.append(("负对照 " + name, ok))
    print(("PASS " if ok else "FAIL ") + "负对照 " + name + ((" | " + detail) if detail else ""))


# ---------------------------------------------------------------- 1 交流反谐振
def regime1():
    print("\n== 1 交流反谐振 ==")
    R, X = sp.symbols("R X", positive=True)
    Z1, Z2 = R + sp.I * X, R - sp.I * X
    Zp = sp.simplify(Z1 * Z2 / (Z1 + Z2))
    check("对称槽路 Z_par 为 (R^2+X^2)/(2R)", sp.simplify(Zp - (R**2 + X**2) / (2 * R)) == 0, str(Zp))
    # |Z_par| > |Z1|  <=>  (R^2+X^2)/(2R) > sqrt(R^2+X^2)  <=>  sqrt(R^2+X^2) > 2R  <=>  X^2 > 3R^2
    thr = sp.solve(sp.Eq((R**2 + X**2) / (2 * R), sp.sqrt(R**2 + X**2)), X)
    check("越过两支模长的阈值为 X = sqrt(3) R", thr == [sp.sqrt(3) * R], str(thr))
    cases = {(3, 4): F(25, 6), (5, 12): F(169, 10), (1, 10): F(101, 2), (1, 100): F(10001, 2)}
    for (r, x), exp in cases.items():
        z1, z2 = sp.Integer(r) + sp.I * x, sp.Integer(r) - sp.I * x
        zp = sp.nsimplify(sp.simplify(z1 * z2 / (z1 + z2)))
        m = sp.sqrt(r * r + x * x)
        h = m / 2
        I1 = sp.simplify(zp / z1)
        circ = sp.simplify(sp.Abs(zp / z2 - zp / z1))
        check(f"{r}±{x}j: Z_par={exp}", zp == sp.Rational(exp.numerator, exp.denominator),
              f"Z/H={float(zp / h):.6f} Z/min={float(zp / m):.6f} |I1|/I={float(sp.Abs(I1)):.6f} |I2-I1|/I={float(circ):.4f} 超过两支={bool(zp > m)}")
    za1, za2 = 1 + 10 * sp.I, -sp.Rational(101, 10) * sp.I
    zap = sp.simplify(za1 * za2 / (za1 + za2))
    Ia1, Ia2 = sp.simplify(zap / za1), sp.simplify(zap / za2)
    m1, m2 = sp.sqrt(101), sp.Rational(101, 10)
    ha = m1 * m2 / (m1 + m2)
    check("非对称 1+10j || -10.1j: Z_par=101", zap == 101,
          f"H={float(ha):.6f} Z/H={float(zap / ha):.6f} |I1|={float(sp.Abs(Ia1)):.6f} |I2|={float(sp.Abs(Ia2)):.6f}")
    check("非对称槽路为对称槽路的 2 倍（101 对 50.5）", zap == 2 * sp.Rational(101, 2))
    check("正对照 X=0: 3||5=15/8", sp.Integer(3) * 5 / (3 + 5) == sp.Rational(15, 8))
    negctl("把 3±4j 的期望值改成 25/7", sp.Rational(25, 6) == sp.Rational(25, 7))
    negctl("3±4j (Q=4/3<sqrt3) 不应越过两支模长", sp.Rational(25, 6) > 5)


# ---------------------------------------------------------------- 2 电热耦合
def ntc_setup(B=3000.0):
    R0, T0, Ta, G, C = 100.0, 300.0, 300.0, 0.05, 0.5
    Rf = lambda T: R0 * np.exp(B * (1.0 / T - 1.0 / T0))
    return R0, T0, Ta, G, C, Rf


def regime2():
    print("\n== 2A NTC 抢流 ==")
    B = 3000.0
    R0, T0, Ta, G, C, Rf = ntc_setup(B)
    # 单支在电压 V 下的稳态：V^2/R(T) = G (T - Ta)，V(T) = sqrt(G (T-Ta) R(T))
    Vof = lambda T: math.sqrt(G * (T - Ta) * Rf(T))
    # 拐点：d ln V/dT = 0 → 1/(T-Ta) - B/T^2 = 0
    Tp = brentq(lambda T: 1.0 / (T - Ta) - B / T**2, Ta + 1e-6, 1000.0)
    Tu = brentq(lambda T: 1.0 / (T - Ta) - B / T**2, 1000.0, 5000.0)
    Icrit = 2.0 * Vof(Tp) / Rf(Tp)
    check("拐点 T_peak=338.104996 K、T_upper=2661.895004 K", abs(Tp - 338.104996) < 1e-6 and abs(Tu - 2661.895004) < 1e-6,
          f"T_peak={Tp:.6f} T_upper={Tu:.6f} R={Rf(Tp):.6f} I_crit={Icrit:.6f}")
    check("I_crit=0.484992 A、R(T_peak)=32.399842 Ω", abs(Icrit - 0.484992) < 1e-6 and abs(Rf(Tp) - 32.399842) < 1e-6)

    T1s, T2s = sp.symbols("T1 T2", positive=True)
    Is = sp.symbols("I", positive=True)
    Rs = lambda T: R0 * sp.exp(B * (1 / T - 1 / T0))
    Vexpr = Is * Rs(T1s) * Rs(T2s) / (Rs(T1s) + Rs(T2s))
    f1 = (Vexpr**2 / Rs(T1s) - G * (T1s - Ta)) / C
    f2 = (Vexpr**2 / Rs(T2s) - G * (T2s - Ta)) / C
    J = sp.Matrix([f1, f2]).jacobian([T1s, T2s])
    Jf = sp.lambdify((T1s, T2s, Is), J, "numpy")

    def roots_at_V(V):
        g = lambda T: V * V / Rf(T) - G * (T - Ta)
        grid = np.linspace(Ta + 1e-9, 3000.0, 60001)
        vals = np.array([g(t) for t in grid])
        out = []
        for i in np.nonzero(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]:
            out.append(brentq(g, grid[i], grid[i + 1], xtol=1e-13))
        return out

    printed = {
        0.40: dict(Ts=331.1929, Vs=7.7982, lam=(-0.185313, -0.014687)),
        1.00: dict(Ts=372.0691, Vs=7.2069, lam=(-0.256179, 0.056179), T=(411.4788, 310.3671), R=(6.6589, 71.6034),
                   Vf=6.0923, drop=-15.47, share=(91.49, 8.51), ratio=10.75, eig=(-0.27381, -0.06331)),
        1.20: dict(Ts=382.7943, Vs=6.8995, lam=(-0.269508, 0.069508), T=(427.7617, 308.4870), R=(5.0451, 75.9484),
                   Vf=5.6770, drop=-17.72, share=(93.77, 6.23), ratio=15.05, eig=(-0.28952, -0.07043)),
    }
    for I, p in printed.items():
        Ts = brentq(lambda T: (I / 2) ** 2 * Rf(T) - G * (T - Ta), Ta + 1e-9, 3000.0, xtol=1e-13)
        Vs = I / 2 * Rf(Ts)
        ev = np.sort(np.linalg.eigvals(np.array(Jf(Ts, Ts, I), dtype=float)).real)
        # 对称模与反对称模
        Jm = np.array(Jf(Ts, Ts, I), dtype=float)
        lam_sym, lam_anti = Jm[0, 0] + Jm[0, 1], Jm[0, 0] - Jm[0, 1]
        check(f"I={I:.2f} 对称解 T_s、V_s、(λ_sym, λ_anti)",
              abs(Ts - p["Ts"]) < 1e-4 and abs(Vs - p["Vs"]) < 1e-4 and abs(lam_sym - p["lam"][0]) < 1e-6 and abs(lam_anti - p["lam"][1]) < 1e-6,
              f"Ts={Ts:.4f} Vs={Vs:.4f} λ=({lam_sym:+.6f},{lam_anti:+.6f}) 特征值={ev.round(6).tolist()}")
        if "T" not in p:
            check(f"I={I:.2f} 低于 I_crit 时对称解稳定", lam_anti < 0 and lam_sym < 0)
            continue
        # 抢流平衡：两支共享端压 V，支路 1 取中间根（>T_peak），支路 2 取低根（<T_peak），I1+I2=I
        def resid(V):
            rts = roots_at_V(V)
            lo = [t for t in rts if t < Tp]
            mid = [t for t in rts if Tp < t < Tu]
            if not lo or not mid:
                return None
            return V / Rf(mid[0]) + V / Rf(lo[0]) - I, mid[0], lo[0]
        Vgrid = np.linspace(0.5, Vof(Tp) - 1e-6, 400)
        rs = [(v, resid(v)) for v in Vgrid]
        rs = [(v, r) for v, r in rs if r is not None]
        sols = []
        for (va, ra), (vb, rb) in zip(rs[:-1], rs[1:]):
            if np.sign(ra[0]) != np.sign(rb[0]):
                Vf = brentq(lambda v: resid(v)[0], va, vb, xtol=1e-13)
                sols.append(Vf)
        check(f"I={I:.2f} 在（中间根, 低根）组合中恰有一个抢流平衡", len(sols) == 1, f"解数={len(sols)}")
        Vf = sols[0]
        _, T1, T2 = resid(Vf)
        r1, r2 = Rf(T1), Rf(T2)
        I1, I2 = Vf / r1, Vf / r2
        evf = np.sort(np.linalg.eigvals(np.array(Jf(T1, T2, I), dtype=float)).real)
        drop = (Vf / Vs - 1) * 100
        ok = (abs(T1 - p["T"][0]) < 1e-4 and abs(T2 - p["T"][1]) < 1e-4 and abs(r1 - p["R"][0]) < 1e-4
              and abs(r2 - p["R"][1]) < 1e-4 and abs(Vf - p["Vf"]) < 1e-4 and abs(drop - p["drop"]) < 0.005
              and abs(I1 / I * 100 - p["share"][0]) < 0.005 and abs(I1 / I2 - p["ratio"]) < 0.005
              and abs(evf[0] - p["eig"][0]) < 1e-5 and abs(evf[1] - p["eig"][1]) < 1e-5)
        check(f"I={I:.2f} 抢流平衡与原文表格一致", ok,
              f"T=({T1:.4f},{T2:.4f}) R=({r1:.4f},{r2:.4f}) Vf={Vf:.4f} ({drop:+.2f}%) 分流={I1/I*100:.2f}%/{I2/I*100:.2f}% 比={I1/I2:.2f} 特征值={evf.round(5).tolist()}")
        check(f"I={I:.2f} 抢流平衡两特征值均为负（局部稳定）", evf.max() < 0)
    # 负对照：B < 4 Ta 时单支 V(T) 单调，无拐点，λ_anti 恒负
    Bn = 1100.0
    _, _, _, _, _, Rn = ntc_setup(Bn)
    Ts = np.linspace(300.001, 3000, 20000)
    lam_anti_n = (G / C) * (Bn * (Ts - Ta) / Ts**2 - 1)
    negctl("B=1100 K (<4T_a) 不应出现 λ_anti>0", bool((lam_anti_n > 0).any()))

    print("\n== 2B PTC 自热 ==")
    Rk, R0k = sp.symbols("R_k R0k", positive=True)
    alpha, Gp, V = sp.Rational(4, 1000), sp.Rational(49, 100), sp.Integer(15)
    hot = {}
    for r0 in (3, 5):
        sol = [s for s in sp.solve(sp.Eq(Rk, r0 * (1 + alpha * V**2 / (Gp * Rk))), Rk) if s.is_positive]
        hot[r0] = sp.nsimplify(sol[0])
    rp_h = hot[3] * hot[5] / (hot[3] + hot[5])
    I1, I2 = V / hot[3], V / hot[5]
    check("PTC 热态 R1=30/7、R2=45/7、R_p=18/7", hot[3] == sp.Rational(30, 7) and hot[5] == sp.Rational(45, 7) and rp_h == sp.Rational(18, 7),
          f"ΔT1={float(V**2/(Gp*hot[3])):.2f} K ΔT2={float(V**2/(Gp*hot[5])):.2f} K 相对冷态 {float(rp_h/sp.Rational(15,8)-1)*100:+.2f}%")
    check("PTC I1=7/2、I2=7/3、总电流 35/6、I1/I2=3/2（较 5/3 低 10.00%）",
          I1 == sp.Rational(7, 2) and I2 == sp.Rational(7, 3) and I1 + I2 == sp.Rational(35, 6) and I1 / I2 == sp.Rational(3, 2)
          and (I1 / I2) / sp.Rational(5, 3) == sp.Rational(9, 10))
    sol0 = [s for s in sp.solve(sp.Eq(Rk, 3 * (1 + 0 * V**2 / (Gp * Rk))), Rk) if s.is_positive]
    check("正对照 α=0 回到 3 Ω", sol0 == [3])


# ---------------------------------------------------------------- 3 互感与有源支路
def coupled(L1, L2, M, aiding):
    s = 1 if aiding else -1
    Lm = sp.Matrix([[L1, s * M], [s * M, L2]])
    if Lm.det() == 0:
        # 奇异：存在 dI/dt 使端压为零 → 等效 0 H（短路）
        return sp.Integer(0), None
    rates = Lm.inv() * sp.Matrix([1, 1])  # 端压 1 V 时各支路 dI/dt
    tot = rates[0] + rates[1]
    return sp.nsimplify(1 / tot), (sp.nsimplify(rates[0] / tot), sp.nsimplify(rates[1] / tot))


def regime3():
    print("\n== 3A 互感耦合 ==")
    R = sp.Rational
    La, sa = coupled(4, 1, 1, True)
    Lo, so = coupled(4, 1, 1, False)
    check("(4,1,M=1) 同向 1 H、份额 (0,1)；反向 3/7 H、份额 (2/7,5/7)；摆动 7/3",
          La == 1 and sa == (0, 1) and Lo == R(3, 7) and so == (R(2, 7), R(5, 7)) and La / Lo == R(7, 3),
          f"同向 {La} {sa}；反向 {Lo} {so}；相对 4/5 {float(La/R(4,5)-1)*100:+.2f}% / {float(Lo/R(4,5)-1)*100:+.2f}%")
    Lr, sr = coupled(4, 1, R(3, 2), True)
    check("(4,1,M=3/2) 同向 7/8 H、份额 (-1/4, 5/4)", Lr == R(7, 8) and sr == (R(-1, 4), R(5, 4)))
    k1a, _ = coupled(4, 1, 2, True)
    k1o, _ = coupled(4, 1, 2, False)
    check("(4,1,M=2,k=1) 两种极性都为 0 H", k1a == 0 and k1o == 0)
    ma, _ = coupled(4, 4, 2, True)
    mo, _ = coupled(4, 4, 2, False)
    check("(4,4,M=2) 同向 3 H、反向 1 H", ma == 3 and mo == 1)
    L0, _ = coupled(4, 1, 0, True)
    check("正对照 M=0 回到 4/5 H", L0 == R(4, 5))
    # 恒等式 L+ - Lmin = -(M-Lmin)^2/(L1+L2-2M)（符号验证，取 L2<=L1）
    L1, L2, M = sp.symbols("L1 L2 M", positive=True)
    Lp = (L1 * L2 - M**2) / (L1 + L2 - 2 * M)
    check("恒等式 L+ − L2 = −(M−L2)^2/(L1+L2−2M)", sp.simplify(Lp - L2 + (M - L2) ** 2 / (L1 + L2 - 2 * M)) == 0)
    negctl("把 (4,1,M=1) 同向值当作 4/5", coupled(4, 1, 1, True)[0] == R(4, 5))

    print("\n== 3B Millman 与齐纳 ==")
    Vn, Iext = sp.symbols("V Iext")
    E1, r1, E2, r2 = 12, 2, 6, 4
    kcl = sp.Eq((E1 - Vn) / r1 + (E2 - Vn) / r2, Iext)
    Voc = sp.solve(kcl.subs(Iext, 0), Vn)[0]
    Ic = sp.Rational(E1 - Voc, r1)
    P = Ic**2 * r1 + ((Voc - E2) / sp.Integer(r2)) ** 2 * r2
    V3 = sp.solve(kcl.subs(Iext, 3), Vn)[0]
    check("Millman V_oc=10 V、环流 1 A、内耗 6 W；I_ext=3 A 时 V=6 V、I2=0",
          Voc == 10 and Ic == 1 and P == 6 and V3 == 6 and (E2 - V3) / sp.Integer(r2) == 0 and (E1 - V3) / sp.Integer(r1) == 3,
          f"V_oc={Voc} I_circ={Ic} P={P} V(3A)={V3} V/I={V3/3}")
    check("正对照 E1=E2=0 时为无源 4/3 Ω", sp.solve(sp.Eq((0 - Vn) / 2 + (0 - Vn) / 4, -1), Vn)[0] == sp.Rational(4, 3))
    Vz = sp.solve(sp.Eq(Vn / 3 + (Vn - 6) / 1, 6), Vn)[0]
    check("齐纳 I=6 A 时 V=9 V，割线 3/2 Ω、微分 3/4 Ω", Vz == 9 and Vz / 6 == sp.Rational(3, 2) and sp.Rational(3, 4) == sp.Rational(3 * 1, 3 + 1))
    check("齐纳 I=1 A 时 V=3 V（未击穿，3 V<6 V）", sp.Integer(1) * 3 == 3 and 3 < 6)


# ---------------------------------------------------------------- 4 取整与浮点
def first_true(mask):
    idx = np.argwhere(mask)
    return tuple(int(v) for v in idx[0]) if len(idx) else None


def triple_assoc(tbl, lo, hi):
    a = np.arange(lo, hi + 1)
    A, Bm, Cm = np.meshgrid(a, a, a, indexing="ij")
    lhs = tbl[tbl[A, Bm], Cm]
    rhs = tbl[A, tbl[Bm, Cm]]
    bad = lhs != rhs
    w = first_true(bad)
    w = None if w is None else tuple(x + lo for x in w)
    return int(bad.sum()), w, int(np.abs(lhs - rhs).max()), lhs, rhs


def regime4():
    print("\n== 4A 整数取整结合律 ==")
    n = 65
    tf = np.zeros((n, n), dtype=np.int64)
    tu = np.zeros((n, n), dtype=np.int64)
    te = np.zeros((n, n), dtype=np.int64)
    for i in range(1, n):
        for j in range(1, n):
            q = F(i * j, i + j)
            tf[i, j] = math.floor(q)
            tu[i, j] = math.floor(q + F(1, 2))
            te[i, j] = round(q)  # Fraction 的 round：平分时取偶
    exp = [("floor", tf, 1, 67648, (2, 3, 6), (0, 1)), ("floor", tf, 2, 67648, (2, 3, 6), (0, 1)),
           ("floor", tf, 3, 59970, (3, 3, 6), (0, 1)), ("half_up", tu, 1, 43766, (2, 6, 6), (2, 1)),
           ("half_even", te, 1, 43974, (1, 2, 2), (1, 0))]
    for name, t, lo, ef, ew, evals in exp:
        c, w, mg, lhs, rhs = triple_assoc(t, lo, 64)
        tot = (64 - lo + 1) ** 3
        got = (int(lhs[tuple(x - lo for x in w)]), int(rhs[tuple(x - lo for x in w)]))
        check(f"{name} [{lo}..64]^3 失效 {ef}、首例 {ew} 为 {evals[0]} 对 {evals[1]}、最大差 1",
              c == ef and w == ew and got == evals and mg == 1, f"{c}/{tot}={c/tot*100:.2f}% 首例={w} {got} 最大差={mg}")
    # 负对照：用精确有理数代替取整，结合律应无失效
    exact_fail = 0
    for a in range(1, 17):
        for b in range(1, 17):
            for cc in range(1, 17):
                ab = F(a * b, a + b)
                bc = F(b * cc, b + cc)
                exact_fail += (ab * cc / (ab + cc)) != (a * bc / (a + bc))
    check("正对照 精确有理数 [1..16]^3 结合律失效 0", exact_fail == 0)
    negctl("把 floor 的失效数改为 67647", triple_assoc(tf, 1, 64)[0] == 67647)

    def pf(x, y):
        return 0 if x == 0 or y == 0 else (x * y) // (x + y)
    for Rr, N, ex, et, el in ((16, 8, F(2), 2, 0), (64, 16, F(4), 4, 0), (100, 16, F(25, 4), 6, 2)):
        seq = [Rr]
        acc = Rr
        for _ in range(N - 1):
            acc = pf(acc, Rr)
            seq.append(acc)
        cur = [Rr] * N
        while len(cur) > 1:
            cur = [pf(cur[k], cur[k + 1]) for k in range(0, len(cur), 2)]
        check(f"{N}×{Rr} Ω：精确 {ex}，二叉树 {et}，左折 {el}", F(Rr, N) == ex and cur[0] == et and acc == el,
              "左折序列 " + "->".join(map(str, seq)) if Rr == 64 else "")

    print("\n== 4B IEEE-754 ==")
    with np.errstate(all="ignore"):
        for dt, tag, e in ((np.float64, "f64", dict(ic=43, dis=21867, am=27, ti=57220, tm=129038)),
                           (np.float32, "f32", dict(ic=182, dis=22876, am=52, ti=63500, tm=127144))):
            one = dt(1)
            a = np.arange(1, 256, dtype=dt)
            A, Bm = np.meshgrid(a, a, indexing="ij")
            inv = one / (one / A + one / Bm)
            mul = (A * Bm) / (A + Bm)
            ai = np.arange(1, 256)
            Ai, Bi = np.meshgrid(ai, ai, indexing="ij")
            integ = (Ai * Bi) % (Ai + Bi) == 0
            exv = ((Ai * Bi) // (Ai + Bi)).astype(dt)
            n_int = int(integ.sum())
            mi = int((integ & (inv != exv)).sum())
            mm = int((integ & (mul != exv)).sum())
            dis = int((inv != mul).sum())
            fw = first_true(integ & (inv != exv))
            fd = first_true(inv != mul)
            dg = np.arange(1, 256, dtype=dt)
            am = int((dt(4) * (one / (one / dg + one / dg)) != dt(2) * dg).sum())
            amw = int(np.argmax(dt(4) * (one / (one / dg + one / dg)) != dt(2) * dg)) + 1
            check(f"{tag} 整数对 {n_int} 个中倒数和错 {e['ic']}、积除和错 0、两式不同 {e['dis']}、对角 AM-HM 错 {e['am']}",
                  n_int == 531 and mi == e["ic"] and mm == 0 and dis == e["dis"] and am == e["am"],
                  f"倒数和首例 {tuple(x+1 for x in fw)}→{inv[fw]!r}；不同首例 {tuple(x+1 for x in fd)}；对角首例 r={amw}")
            b = np.arange(1, 65, dtype=dt)
            A3, B3, C3 = np.meshgrid(b, b, b, indexing="ij")
            fi = lambda x, y: one / (one / x + one / y)
            fm = lambda x, y: (x * y) / (x + y)
            for nm, f, ec, ew in (("倒数和", fi, e["ti"], (1, 1, 3)), ("积除和", fm, e["tm"], (1, 1, 4))):
                lhs, rhs = f(f(A3, B3), C3), f(A3, f(B3, C3))
                bad = lhs != rhs
                w = tuple(x + 1 for x in first_true(bad))
                extra = ""
                okulp = True
                if dt is np.float64:
                    ul = np.abs(lhs.view(np.int64) - rhs.view(np.int64))
                    mu = int(ul.max())
                    wu = tuple(x + 1 for x in np.unravel_index(int(np.argmax(ul)), ul.shape))
                    extra = f" 最大 ULP={mu} 位于 {wu}"
                    okulp = mu == 4
                check(f"{tag} {nm} [1..64]^3 结合律失效 {ec}、首例 {ew}", int(bad.sum()) == ec and w == ew and okulp,
                      f"{int(bad.sum())}/262144={bad.sum()/262144*100:.2f}% 首例 {w}{extra}")
        for Rv, em, ei in ((1e200, "inf", "ok"), (1e308, "nan", "ok"), (1e-200, "0", "ok"), (1e-309, "0", "0")):
            x = np.float64(Rv)
            m = (x * x) / (x + x)
            i = 1.0 / (1.0 / x + 1.0 / x)
            s = x / (1.0 + x / x)
            okm = (np.isinf(m) if em == "inf" else np.isnan(m) if em == "nan" else m == 0.0)
            oki = (i == 0.0) if ei == "0" else abs(i / (x / 2) - 1) < 1e-14
            check(f"R={Rv:.0e}: 积除和→{em}，倒数和→{ei}，min/(1+min/max)=R/2", bool(okm and oki and s == x / 2),
                  f"mul={m} inv={i} 无标度={s:.6e}")


# ---------------------------------------------------------------- 5 kernel/parallel
def regime5(root):
    print("\n== 5 kernel/parallel 未约分与非规范元组 ==")
    a = np.arange(1, 256, dtype=np.int64)
    A, Bm = np.meshgrid(a, a, indexing="ij")
    num, den = A * Bm, A + Bm
    g = np.gcd(num, den)
    gi = np.gcd(A, Bm)
    law = g == gi * np.gcd(gi, den // gi)
    check("gcd(r1 r2, r1+r2) = g·gcd(g,(r1+r2)/g) 对全部 65025 对成立", bool(law.all()))
    unred = int((g > 1).sum())
    mg = int(g.max())
    wmg = tuple(int(x) + 1 for x in np.unravel_index(int(np.argmax(g)), g.shape))
    check("未约分 25386/65025、最大 gcd 508 位于 (254,254)", unred == 25386 and mg == 508 and wmg == (254, 254),
          f"{unred}/65025={unred/65025*100:.4f}% 最大 gcd={mg} 位于 {wmg}")
    raw = set(zip(num.ravel().tolist(), den.ravel().tolist()))
    red = set(zip((num // g).ravel().tolist(), (den // g).ravel().tolist()))
    check("原始元组 32640 个，对应有理值 31613 个（多出 1027）", len(raw) == 32640 and len(red) == 31613, f"{len(raw)} / {len(red)}")
    cur = np.arange(0, 256, dtype=np.int64)
    vn, vd = 254 * 255 * 255, 255 + 255
    check("parallel_voltage_exact(254,255,255)=(16516350,510)，gcd=510", (vn, vd) == (16516350, 510) and math.gcd(vn, vd) == 510)
    # 三支路
    b = np.arange(1, 65, dtype=np.int64)
    A3, B3, C3 = np.meshgrid(b, b, b, indexing="ij")
    n3 = A3 * B3 * C3
    d3 = A3 * B3 + B3 * C3 + C3 * A3
    g3 = np.gcd(n3, d3)
    w3 = tuple(int(x) + 1 for x in np.unravel_index(int(np.argmax(g3)), g3.shape))
    check("三支路未约分 186270/262144、最大 gcd 11907 位于 (63,63,63)",
          int((g3 > 1).sum()) == 186270 and int(g3.max()) == 11907 and w3 == (63, 63, 63),
          f"{int((g3>1).sum())} 最大={int(g3.max())} 位于 {w3}")
    # 链式未约分：(n,d) -> (n R, n + d R)；n = R^N，直接按幂次判断
    for Rr, e16, e32, e64 in ((2, 16, 32, 64), (10, 5, 10, 20), (255, 3, 5, 9), (65535, 2, 3, 5)):
        firstN = lambda lim: next(N for N in range(1, 200) if Rr**N > lim)
        got = (firstN(2**16 - 1), firstN(2**32 - 1), firstN(2**64 - 1))
        check(f"链式 R={Rr} 超出 u16/u32/u64 的 N={e16}/{e32}/{e64}", got == (e16, e32, e64), str(got))
    # 规格非规范：ParallelRatPair 只要求交叉相乘与 num//den 的性质
    def rat_pair(r1, r2, n, d):
        if r1 + r2 == 0 or d <= 0 or n * (r1 + r2) != d * (r1 * r2):
            return False
        q = F(n, d)
        if r1 > 0 and r2 > 0:
            return q > 0 and 1 / q == F(1, r1) + F(1, r2) and q < min(r1, r2)
        return q == 0
    check("(0,5)->(0,1) 与 (3,6)->(36,18) 都满足 ParallelRatPair 的各条件", rat_pair(0, 5, 0, 1) and rat_pair(3, 6, 36, 18))
    negctl("(3,6)->(9,1)（串联）不应满足 ParallelRatPair", rat_pair(3, 6, 9, 1))
    # 负对照：把输出改为约分后，未约分率应为 0
    negctl("约分后的输出仍有未约分对", bool((np.gcd(num // g, den // g) > 1).any()))
    check("单位抹除 (100,1) 得 100/101，真值 1/11，比 1100/101",
          F(100, 101) / (F(1, 10) / (F(1, 10) + 1)) == F(1100, 101) and F(1, 10) / F(11, 10) == F(1, 11))

    if root is None:
        print("未给原项目文件目录，跳过文件审计")
        return
    print("\n== 5 文件审计（dea53ea7） ==")
    kp, ev = Path(root) / "kp", Path(root) / "ev"
    claimed = {
        "BUILD.bazel": ("f8df1e65f3748d3271507f646369318280b547150ed2bc2c2a2787b3bd488833", 6),
        "src/lib.rt": ("02f16e63ff270825afe33a8fa02bac9956c860832438c78f3063e9e7fff6e5bd", 81),
        "specs/Lib.antt": ("58101fed1a2585b6b4c3b10a2dc78771f4d6d0cc120a9425ec7f8af2d8f4f9bc", 92),
        "proofs/Lib.antt": ("e6bf7434c983798233617cf5d7e9d55649142d182c9b0004769924c152b2bbe9", 563),
        "verify_parallel.py": ("23a4bb224765eb01d35fd0cfe4a8e9336dfefb0fc0ad825ca1620297174aa239", 79),
        "negative_control_parallel.py": ("b2dd64bb81a3e36a994bde1700cf14e91ef6a7374c3cc278504eee03eff29572", 496),
    }
    for rel, (h, nl) in claimed.items():
        data = (kp / rel).read_bytes()
        check(f"{rel} SHA-256 与行数 {nl}", hashlib.sha256(data).hexdigest() == h and data.count(b"\n") == nl)
    bad = bytearray((kp / "src/lib.rt").read_bytes())
    bad[100] ^= 1
    negctl("lib.rt 改动 1 个字节后摘要仍相同", hashlib.sha256(bytes(bad)).hexdigest() == claimed["src/lib.rt"][0])
    nc = (kp / "negative_control_parallel.py").read_text(encoding="utf-8")
    pinned_nc = set(re.findall(r'"([0-9a-f]{64})"', nc.split("MUTANTS")[0]))
    rc = (ev / "receipt.json").read_text(encoding="utf-8")
    pinned_rc = set(re.findall(r"[0-9a-f]{64}", rc))
    print(f"  negative_control_parallel.py 固定的摘要数={len(pinned_nc)}，receipt.json 中与 6 个文件相符的摘要数={len([h for h,_ in claimed.values() if h in pinned_rc])}")
    own = claimed["negative_control_parallel.py"][0]
    check("措辞核对：negative_control_parallel.py 自身摘要既不在自身固定表也不在 receipt.json（原文称 6 个都与固定摘要一致）",
          own not in pinned_nc and own not in pinned_rc and len(pinned_nc) == 5)
    lib = (kp / "src/lib.rt").read_text(encoding="utf-8").splitlines()
    check("lib.rt 第 49–51 行返回未约分 (r1*r2, r1+r2)",
          "(r1 as u16) * (r2 as u16)" in lib[48] and "(r1 as u16) + (r2 as u16)" in lib[49] and "Some((num, den))" in lib[50])
    check("lib.rt 第 74–77 行电压返回未约分 (I*r1*r2, r1+r2)",
          "(r1 as u32) * (r2 as u32)" in lib[73] and "(current as u32) * prod" in lib[74] and "Some((num, den))" in lib[76])
    pubfns = [l for l in lib if l.startswith("pub fn")]
    check("lib.rt 只有 3 个 pub fn，且都只接受两个电阻", len(pubfns) == 3 and all(l.count("r1: u8") == 1 and "r3" not in l for l in pubfns),
          "; ".join(p.split("(")[0] for p in pubfns))
    check("lib.rt 第 29 行 (0,0) 判为未定义", lib[28].strip() == "r1 != 0 || r2 != 0")
    pr = (kp / "proofs/Lib.antt").read_text(encoding="utf-8").splitlines()
    npub = sum(1 for l in pr if l.startswith("pub ") and not l.startswith("pub ruleset"))
    nrs = sum(1 for l in pr if l.startswith("pub ruleset"))
    check("proofs/Lib.antt 有 35 条 pub 定理/见证与 1 个 ruleset", npub == 35 and nrs == 1)
    names = [l.split()[1] for l in pr if l.startswith("pub ") and not l.startswith("pub ruleset")]
    check("证明中无单调性、齐次性、min/2 下界、gcd 规范化定理（按名称和正文检索）",
          not any(re.search(r"mono|scale|homog|gcd|coprime|reduc|canon", n) for n in names)
          and not re.search(r"gcd|coprime", "\n".join(pr)), "已有定理: " + ",".join(names[:6]) + " ...")
    lines_named = {n: i + 1 for i, l in enumerate(pr) for n in [l.split()[1] if l.startswith("pub ") else ""] if n}
    want = {"harmonic_eq_formula": 145, "reciprocal_law_iff_formula": 175, "reciprocal_law_unique": 194, "harmonic_lt_min": 221,
            "harmonic_comm": 214, "harmonic_assoc": 240, "harmonic_three_formula": 298, "four_harmonic_le_series_rat": 363,
            "harmonic_lt_series_rat": 377, "single_short_left": 389, "single_short_right": 396, "double_short_excluded": 61,
            "witness_nonclosure_1_1": 480}
    check("原文列出的 13 条定理所在行号全部吻合", all(lines_named.get(k) == v for k, v in want.items()),
          str({k: lines_named.get(k) for k, v in want.items() if lines_named.get(k) != v}))
    muts = re.findall(r'^    "([a-z0-9_]+)": \{', nc, flags=re.M)
    check("变异体恰为 4 个：truncate_int_div、series_sum_confusion、allow_zero_denominator、narrow_u16_voltage",
          sorted(muts) == sorted(["truncate_int_div", "series_sum_confusion", "allow_zero_denominator", "narrow_u16_voltage"]), str(muts))
    import json
    rec = json.loads((ev / "recheck.json").read_text(encoding="utf-8"))
    p = [k for k in rec["kernels"] if k["kernel"] == "parallel"][0]
    check("recheck.json：PR 304、定理摘要 1df07180…、4 个被拒变异体",
          p["pr"] == 304 and p["theorem_sha256"] == "1df0718076290a799392ad46570038949c5ed841ce612b475684f481de01933d"
          and len(p["rejected_by_theorem"]) == 4)


def controls():
    print("\n== OpenStax 正对照 ==")
    check("例 10.3：1||2||2 = 1/2 Ω，3 V 时 6 A", 1 / (F(1) + F(1, 2) + F(1, 2)) == F(1, 2) and F(3) / F(1, 2) == 6)
    check("3||5 = 15/8 Ω，15 V 时 8 A；3||6 = 2 Ω", 1 / (F(1, 3) + F(1, 5)) == F(15, 8) and F(15) / F(15, 8) == 8 and 1 / (F(1, 3) + F(1, 6)) == 2)
    ok = True
    for x in range(1, 65):
        for y in range(1, 65):
            q, m = F(x * y, x + y), min(x, y)
            ok &= F(m, 2) <= q < m and ((q == F(m, 2)) == (x == y)) and F((x + 1) * y, x + 1 + y) > q and F(49 * x * y, 7 * (x + y)) == 7 * q
    check("[1..64]^2 上 min/2 ≤ R_p < min、单调、7 倍齐次", ok)


if __name__ == "__main__":
    root = sys.argv[1] if len(sys.argv) > 1 else None
    regime1()
    regime2()
    regime3()
    regime4()
    regime5(root)
    controls()
    n_ok = sum(ok for _, ok in RESULTS)
    print(f"\n合计 {n_ok}/{len(RESULTS)} 项通过")
