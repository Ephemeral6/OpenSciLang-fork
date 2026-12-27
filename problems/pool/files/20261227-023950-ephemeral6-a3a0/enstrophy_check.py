"""独立复算：两格合并时势涡拟能 Z = 1/2 ∫ h q^2 dA 的损失（Blender & Badin, Fluids 2017, 2, 24 式 (1)(4)(6)）。
运行：python -B enstrophy_check.py
"""
from fractions import Fraction as F
import math
import random
import sympy as sp
import numpy as np
from scipy.integrate import quad

ok = True


def report(name, cond):
    global ok
    ok &= bool(cond)
    print(f"[{'OK' if cond else 'FAIL'}] {name}")


def zcell(S, h, a):
    """单格常值：Z = S * h * (a/h)^2 / 2 = S a^2 / (2h)。"""
    return F(S) * F(a) ** 2 / (2 * F(h))


# ---------- P1 符号恒等式 ----------
S, h1, h2, a1, a2 = sp.symbols("S h1 h2 a1 a2", positive=True)
zf = S * (a1 ** 2 / h1 + a2 ** 2 / h2) / 2
zc = 2 * S * ((a1 + a2) / (h1 + h2)) ** 2 * ((h1 + h2) / 2) / 2  # 面积 2S，h=均值，q=(a均值)/(h均值)
claim = S * (a1 * h2 - a2 * h1) ** 2 / (2 * h1 * h2 * (h1 + h2))
report("P1 Z细-Z粗 与闭式相等（sympy 化简为 0）", sp.simplify(zf - zc - claim) == 0)
# 等号条件：分子为零 <=> a1/h1 = a2/h2
report("P1 分子 (a1 h2 - a2 h1)^2 = h1^2 h2^2 (q1-q2)^2",
       sp.simplify((a1 * h2 - a2 * h1) ** 2 - (h1 * h2) ** 2 * (a1 / h1 - a2 / h2) ** 2) == 0)

# ---------- P2 三个算例 ----------
def merge(h, a):
    hs, as_ = sum(map(F, h)), sum(map(F, a))
    fine = sum(zcell(1, hi, ai) for hi, ai in zip(h, a))
    coarse = zcell(2, hs / 2, as_ / 2)
    return hs, as_, fine, coarse

f = 2  # f = 2Ω
cases = {
    "平底静水": ((2, 2), (0, 0)),
    "h=(1,3), ζ=(-1,1)": ((1, 3), (-1, 1)),
    "h=(1,3), ζ=(1,-1)": ((1, 3), (1, -1)),
}
expect = {"平底静水": F(2), "h=(1,3), ζ=(-1,1)": F(2), "h=(1,3), ζ=(1,-1)": F(14, 3)}
for k, (h, z) in cases.items():
    a = tuple(zi + f for zi in z)
    hs, as_, fine, coarse = merge(h, a)
    print(f"    {k}: a={a} 水量={hs} ∫a={as_} 粗格 h={hs/2} a={as_/2} Z粗={coarse} Z细={fine} 损失={fine-coarse}")
    report(f"P2 {k}", hs == 4 and as_ == 4 and coarse == 2 and fine == expect[k])
report("P2 损失 8/3", merge((1, 3), (3, 1))[2] - 2 == F(8, 3))
qeq = (F(3, 1) + F(1, 3)) / 2
print(f"    q 等权平均 = {qeq}，对应粗格 a = h·q = {2*qeq}（应为 2）")
report("P2 q 等权平均为 5/3 且不保持 ∫a dA", qeq == F(5, 3) and 2 * qeq != 2)

# ---------- P3 光滑场 ----------
ell, W, H, f0, z0 = 1.3, 0.7, 2.0, 1.0e-4, 3.0e-5
B = 2 * ell * W
v = lambda x: -z0 * ell * math.cos(math.pi * x / ell) / math.pi
dx = 1e-6
xs = np.linspace(0.1, 2 * ell - 0.1, 7)
fd_err = max(abs((v(x + dx) - v(x - dx)) / (2 * dx) - z0 * math.sin(math.pi * x / ell)) for x in xs)
report(f"P3 有限差分 ∂v/∂x = ζ0 sin(πx/ℓ)（最大误差 {fd_err:.2e}，相对 ζ0 {fd_err/z0:.1e}）", fd_err / z0 < 1e-6)
zeta = lambda x: z0 * math.sin(math.pi * x / ell)
Zc = W * quad(lambda x: H * ((zeta(x) + f0) / H) ** 2 / 2, 0, 2 * ell, epsabs=0, epsrel=1e-13)[0]
m1 = quad(zeta, 0, ell)[0] / ell
m2 = quad(zeta, ell, 2 * ell)[0] / ell
Z2 = sum((B / 2) * H * ((m + f0) / H) ** 2 / 2 for m in (m1, m2))
Z1 = B * H * (f0 / H) ** 2 / 2
k = B / (2 * H)
print(f"    两半均值 {m1/z0:.12f}, {m2/z0:.12f}（2/π = {2/math.pi:.12f}）")
report("P3 Z = B/(2H)(f²+ζ0²/2)", abs(Zc / (k * (f0 ** 2 + z0 ** 2 / 2)) - 1) < 1e-10)
report("P3 Z2 = B/(2H)(f²+4ζ0²/π²)", abs(Z2 / (k * (f0 ** 2 + 4 * z0 ** 2 / math.pi ** 2)) - 1) < 1e-10)
ratio = (Z2 - Z1) / (Zc - Z1)
print(f"    (Z2-Z1)/(Z-Z1) = {ratio:.12f}，8/π² = {8/math.pi**2:.12f}")
report("P3 比值 8/π²", abs(ratio - 8 / math.pi ** 2) < 1e-9)

# ---------- P4 干点极限 ----------
eps = sp.symbols("epsilon", positive=True)
zA = sp.limit(eps ** 2 * (eps ** 2 / eps ** 2) ** 2 / 2, eps, 0, "+")
zB = sp.limit(eps ** 2 * (eps / eps ** 2) ** 2 / 2, eps, 0, "+")
report(f"P4 极限 Z/U：a=ε² → {zA}，a=ε → {zB}", zA == 0 and zB == sp.Rational(1, 2))

# ---------- P5 整数接口穷举 ----------
maxN, minD, maxD, bad = 0, 10 ** 18, 0, 0
for x in range(1, 256):
    for y in range(1, 256):
        D = 2 * x * y * (x + y)
        minD, maxD = min(minD, D), max(maxD, D)
        for e in range(0, 9):
            p, q0 = e * (x + y), 6 * x + 2 * y
            N = p * p + q0 * q0 - 2 * p * q0
            maxN = max(maxN, p * p + q0 * q0)
            A1, A2 = e - 2, 6 - e
            if F(N, D) != zcell(1, x, A1) + zcell(1, y, A2) - zcell(2, F(x + y, 2), F(A1 + A2, 2)):
                bad += 1
print(f"    穷举 {255*255*9} 组：不符 {bad}，max(p²+q0²) = {maxN}，D ∈ [{minD}, {maxD}]")
report("P5 N/D 等于精确损失且界限正确", bad == 0 and maxN == 20808000 and minD == 4 and maxD == 66325500)

# ---------- 正对照 ----------
rng = random.Random(1)
z_eq = []
for _ in range(1000):
    hh1, hh2 = F(rng.randint(1, 999), 7), F(rng.randint(1, 999), 7)
    q = F(rng.randint(-999, 999), 13)
    z_eq.append(zcell(1, hh1, q * hh1) + zcell(1, hh2, q * hh2) - zcell(2, (hh1 + hh2) / 2, q * (hh1 + hh2) / 2))
report("正对照 1：q1=q2 的 1000 组损失全为 0", all(t == 0 for t in z_eq))
minloss = None
for _ in range(2000):
    n = rng.randint(2, 6)
    hs = [F(rng.randint(1, 999), 11) for _ in range(n)]
    as_ = [F(rng.randint(-999, 999), 17) for _ in range(n)]
    fine = sum(zcell(1, a, b) for a, b in zip(hs, as_))
    coarse = zcell(n, sum(hs) / n, sum(as_) / n)
    minloss = fine - coarse if minloss is None else min(minloss, fine - coarse)
report(f"正对照 2：n=2..6 格随机合并 2000 组，最小损失 {float(minloss):.3e} ≥ 0", minloss >= 0)

# ---------- 负对照 ----------
# 符号取决于 h1*h2*(h1+h2)：h=(1,-3) 时该积为正，损失仍为正（25/3），不能作负对照；
# h=(2,-1) 时该积为负，损失变负。两者都打印。
neg0 = merge((1, -3), (3, 1))
print(f"    h=(1,-3)：h1h2(h1+h2) = 6 > 0，Z细-Z粗 = {neg0[2]-neg0[3]}（仍非负）")
neg = merge((2, -1), (3, 1))
report(f"负对照 1：h=(2,-1) 时 Z细-Z粗 = {neg[2]-neg[3]} < 0（正水深前提必要）", neg[2] - neg[3] < 0)
wrong = S * (a1 ** 2 * h2 ** 2 + a2 ** 2 * h1 ** 2 + 2 * a1 * a2 * h1 * h2) / (2 * h1 * h2 * (h1 + h2))
report("负对照 2：交叉项符号写反后与 Z细-Z粗 不等", sp.simplify(zf - zc - wrong) != 0)
zc_bad = 2 * 2 * qeq ** 2 / 2
report(f"负对照 3：粗格用 q 等权平均，Z粗={zc_bad}，损失 {F(14,3)-zc_bad} < 0", F(14, 3) - zc_bad < 0)
hs, as_, _, _ = merge((1, 3), (1 + f, 1 + f))
report(f"负对照 4：ζ=(1,1) 时 ∫a dA = {as_} ≠ 4", as_ != 4)
Z2b = k * (f0 ** 2 + z0 ** 2 / math.pi ** 2)
ratio_b = (Z2b - Z1) / (Zc - Z1)
report(f"负对照 5：均值误用 1/π，比值 {ratio_b:.6f} ≠ 8/π²", abs(ratio_b - 8 / math.pi ** 2) > 1e-3)

print("\n总判定：", "全部通过" if ok else "存在失败")
