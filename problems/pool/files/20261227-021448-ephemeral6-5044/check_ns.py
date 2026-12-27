"""独立复算 Jin & Li (2023) Mathematics 11, 1942 中系统 (10) 的稳定性与 Neimark–Sacker 分岔。

系统 (10): x' = y, y' = (1-a) y + b x (1 - x^2)
运行: python check_ns.py   (Python 3.12, numpy 2.x)
"""
import math
import random
import numpy as np

TOL = 1e-9


def jac(a, b, x, flip_q=False):
    c = b * (1 - 3 * x * x)
    if flip_q:  # 错误注入：把行列式 q 的符号翻转
        c = -c
    return np.array([[0.0, 1.0], [c, 1 - a]])


def classify(J):
    m = np.abs(np.linalg.eigvals(J))
    if np.any(np.abs(m - 1) < TOL):
        return "non-hyperbolic"
    inside = int(np.sum(m < 1))
    return {2: "sink", 0: "source", 1: "saddle"}[inside]


def xplus(a, b):
    return math.sqrt(1 - a / b)


# ---------- A. 定理 2（E0）与定理 3（E+）逐条检验 ----------
# 每条: (名称, 区域判定, 原文结论, 对调后的结论)
SWAP = {"sink": "source", "source": "sink"}
thm2 = [
    ("T2 1(a)i  a>b,a<2-b,b<-1", lambda a, b: a > b and a < 2 - b and b < -1, "sink"),
    ("T2 1(a)iii a>b,a<2-b,b>-1", lambda a, b: a > b and a < 2 - b and b > -1, "source"),
    ("T2 1(c)   a>b,a>2-b", lambda a, b: a > b and a > 2 - b, "saddle"),
    ("T2 3(a)   a<b,a<2-b", lambda a, b: a < b and a < 2 - b, "saddle"),
    ("T2 3(c)   a<b,a>2-b", lambda a, b: a < b and a > 2 - b, "source"),
]
thm3 = [
    ("T3 1(a)   b<0,a<(b+1)/2", lambda a, b: b < 0 and a < (b + 1) / 2, "saddle"),
    ("T3 1(c)   b<0,a>(b+1)/2", lambda a, b: b < 0 and a > (b + 1) / 2, "source"),
    ("T3 2(a)i  b>a,a<(b+1)/2,a<a0", lambda a, b: b > a and a < (b + 1) / 2 and a < (2 * b - 1) / 3, "sink"),
    ("T3 2(a)iii b>a,a<(b+1)/2,a>a0", lambda a, b: b > a and a < (b + 1) / 2 and a > (2 * b - 1) / 3, "source"),
    ("T3 2(c)   b>a,a>(b+1)/2", lambda a, b: b > a and a > (b + 1) / 2, "saddle"),
]


def audit(rules, point, flip_q=False, n=200000, seed=1):
    rng = random.Random(seed)
    stats = {r[0]: [0, 0, 0, {}] for r in rules}  # 样本数, 合原文, 合对调, 实际分类计数
    for _ in range(n):
        a = rng.uniform(1e-3, 8)
        b = rng.uniform(-8, 8)
        for name, cond, claim in rules:
            if cond(a, b):
                x = 0.0 if point == "E0" else xplus(a, b)
                got = classify(jac(a, b, x, flip_q))
                s = stats[name]
                s[0] += 1
                s[1] += got == claim
                s[2] += got == SWAP.get(claim, claim)
                s[3][got] = s[3].get(got, 0) + 1
    return stats


def show(stats):
    for k, (n, o, w, c) in stats.items():
        print(f"  {k:32s} n={n:6d} 合原文={o:6d} 合对调={w:6d} 实际={c}")


print("== A. 不动点分类（a∈(0,8), b∈(-8,8) 均匀随机 20 万点）==")
print("[E0, 定理 2]")
show(audit(thm2, "E0"))
print("[E+, 定理 3]")
show(audit(thm3, "E+"))
print("[负对照: q 符号翻转后的 E+]")
show(audit(thm3, "E+", flip_q=True, n=50000))

print("\n[正对照: b=0 时 E0 特征值应为 {0, 1-a}]")
for a in (0.3, 1.0, 1.7):
    ev = sorted(np.linalg.eigvals(jac(a, 0.0, 0.0)).real)
    print(f"  a={a}: eig={ev}, 分类={classify(jac(a, 0.0, 0.0))}  (定理 2 第 1(a)iii 条称 b>-1 为源)")

print("\n[边界] b=-1, a=1.5 的 E0:", classify(jac(1.5, -1.0, 0.0)),
      "; b=1.4, a=a0=0.6 的 E+:", classify(jac(0.6, 1.4, xplus(0.6, 1.4))))


# ---------- B. 第一李雅普诺夫系数（坐标无关公式） ----------
def lyap_coeff(A, Bf, Cf):
    """Kuznetsov, Elements of Applied Bifurcation Theory, Neimark–Sacker 系数:
    d = 1/2 Re{ e^{-iθ} [ <p,C(q,q,q̄)> + 2<p,B(q,(I-A)^{-1}B(q,q̄))> + <p,B(q̄,(e^{2iθ}I-A)^{-1}B(q,q))> ] }
    其中 Aq=e^{iθ}q (Im>0), A^T p = e^{-iθ} p, <p,q> = p̄·q = 1, |q|=1。"""
    w, V = np.linalg.eig(A)
    k = int(np.argmax(w.imag))
    lam = w[k]
    q = V[:, k] / np.linalg.norm(V[:, k])
    wt, Vt = np.linalg.eig(A.T)
    kt = int(np.argmin(np.abs(wt - np.conj(lam))))
    p = Vt[:, kt]
    p = p / np.conj(np.vdot(p, q))  # 使 vdot(p,q)=p̄·q=1
    assert abs(np.vdot(p, q) - 1) < 1e-12
    I = np.eye(2)
    h11 = np.linalg.solve(I - A, Bf(q, np.conj(q)))
    h20 = np.linalg.solve(lam ** 2 * I - A, Bf(q, q))
    inner = (np.vdot(p, Cf(q, q, np.conj(q))) + 2 * np.vdot(p, Bf(q, h11))
             + np.vdot(p, Bf(np.conj(q), h20)))
    return 0.5 * (np.conj(lam) * inner).real, lam, q


print("\n== B. 第一李雅普诺夫系数 ==")
print("[正对照: z -> e^{iθ} z (1 + c|z|^2)，|q|=1 归一时应得 d = 2 Re c]")


def num_forms(F, x0, h=1e-3):
    """用中心差分求 F 在 x0 处的二阶、三阶对称多线性形式（实方向），再复线性延拓。"""
    def D2(u, v):
        return (F(x0 + h * (u + v)) - F(x0 + h * (u - v)) - F(x0 - h * (u - v)) + F(x0 - h * (u + v))) / (4 * h * h)

    def D3(u, v, w_):
        s = 0
        for su in (1, -1):
            for sv in (1, -1):
                for sw in (1, -1):
                    s = s + su * sv * sw * F(x0 + h * (su * u + sv * v + sw * w_))
        return s / (8 * h ** 3)

    e = [np.array([1.0, 0.0]), np.array([0.0, 1.0])]
    B = np.array([[D2(e[i], e[j]) for j in range(2)] for i in range(2)])  # B[i,j,:]
    C = np.array([[[D3(e[i], e[j], e[k]) for k in range(2)] for j in range(2)] for i in range(2)])
    Bf = lambda u, v: np.einsum("ijn,i,j->n", B, u, v)
    Cf = lambda u, v, w_: np.einsum("ijkn,i,j,k->n", C, u, v, w_)
    return Bf, Cf


for th, c in ((0.9, -0.7 + 0.3j), (2.0, 0.4 - 1.1j)):
    for sgn, tag in ((1, "原"), (-1, "负对照 c 取反")):
        cc = sgn * c
        def F(X, cc=cc, th=th):
            z = X[0] + 1j * X[1]
            z2 = np.exp(1j * th) * z * (1 + cc * abs(z) ** 2)
            return np.array([z2.real, z2.imag])
        A = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
        Bf, Cf = num_forms(F, np.zeros(2))
        d, lam, q = lyap_coeff(A, Bf, Cf)
        print(f"  θ={th}, c={cc}: d={d:.6f}, 期望 2Re c={2 * cc.real:.6f} [{tag}]")


def system_at_a0(b):
    a0 = (2 * b - 1) / 3
    xs = xplus(a0, b)
    A = jac(a0, b, xs)
    # 精确导数：y' 的二次项 -3 b xs l^2，三次项 -b l^3
    Bf = lambda u, v: np.array([0.0 * u[0], -6 * b * xs * u[0] * v[0]])
    Cf = lambda u, v, w_: np.array([0.0 * u[0], -6 * b * u[0] * v[0] * w_[0]])
    return a0, xs, A, Bf, Cf


def paper_L_closed(b):
    return -3 * (b * b + 4 * b + 5) / (8 * (b + 1))


def paper_L_formula(b):
    """按原文第 3 节列出的 L 公式和 g 导数（ξ02 取 9bi/(4√(3b(5−b)))，即去掉原文根号内的负号）。"""
    s = math.sqrt((b + 1) * (5 - b))
    l1 = (2 - b + 1j * s) / 3
    l2 = np.conj(l1)
    guu = 18 * b / math.sqrt(3 * b * (5 - b))
    guuu = 18 * b / s
    x20 = 1j * guu / 8
    x11 = 1j * guu / 4
    x02 = 1j * guu / 8
    x21 = 1j * guuu / 16
    return (-((1 - 2 * l1) * l2 ** 2 / (1 - l1) * x20 * x11).real
            - 0.5 * abs(x11) ** 2 - abs(x02) ** 2 + (l2 * x21).real)


print("\n[系统 (10) 在 a=a0 处：d 与原文 L 的符号]")
print("   b      a0      θ/π     d(Kuznetsov) 数值差分d   原文L闭式   原文L按公式   d|λ|/da")
for b in (0.6, 1.0, 1.4, 2.5, 3.0, 3.5, 4.0, 4.9):
    a0, xs, A, Bf, Cf = system_at_a0(b)
    d, lam, q = lyap_coeff(A, Bf, Cf)
    def Gm(X, a0=a0, b=b, xs=xs):
        x, y = X[0] + xs, X[1] + xs
        return np.array([y - xs, (1 - a0) * y + b * x * (1 - x * x) - xs])
    Bn, Cn = num_forms(Gm, np.zeros(2))
    dn, _, _ = lyap_coeff(A, Bn, Cn)
    eps = 1e-6
    m1 = max(abs(np.linalg.eigvals(jac(a0 + eps, b, xplus(a0 + eps, b)))))
    m0 = max(abs(np.linalg.eigvals(jac(a0 - eps, b, xplus(a0 - eps, b)))))
    print(f"  {b:4.1f}  {a0:.4f}  {math.atan2(lam.imag, lam.real) / math.pi:.5f}  {d:+.6f}  {dn:+.6f}  "
          f"{paper_L_closed(b):+.6f}  {paper_L_formula(b):+.6f}  {(m1 - m0) / (2 * eps):+.5f}")

b = 3.5
lam = (2 - b + 1j * math.sqrt((b + 1) * (5 - b))) / 3
print(f"\n[强共振] b=7/2: λ(0)={lam:.12f}, |λ|={abs(lam):.12f}, λ^3={lam ** 3:.3e}")
b = 2.0
lam = (2 - b + 1j * math.sqrt((b + 1) * (5 - b))) / 3
print(f"[对照] b=2: λ(0)={lam:.12f}, λ^4={lam ** 4:.3e}")


# ---------- C. 迭代 ----------
def orbit_amp(a, b, x0, y0, n=300000, tail=2000):
    xs = xplus(a, b)
    x, y = x0, y0
    dmax = 0.0
    for i in range(n):
        x, y = y, (1 - a) * y + b * x * (1 - x * x)
        if abs(x) > 1e6:
            return float("inf")
        if i >= n - tail:
            dmax = max(dmax, math.hypot(x - xs, y - xs))
    return dmax


print("\n== C. 长时间迭代：最后 2000 步到 E+ 的最大距离 ==")
for b in (1.4, 1.0, 3.0):
    a0 = (2 * b - 1) / 3
    xs = xplus(a0, b)
    rows = []
    for da in (-0.04, -0.01, -0.0025, 0.0025, 0.01):
        a = a0 + da
        inits = [(xplus(a, b) + 0.02, xplus(a, b))]
        if b == 1.4:
            inits += [(0.05, 0.05), (0.75, 0.75)]
        amps = [orbit_amp(a, b, *ic) for ic in inits]
        rows.append((da, a, amps))
    print(f"[b={b}, a0={a0:.6f}]")
    for da, a, amps in rows:
        ratio = (amps[0] / math.sqrt(-da)) if da < 0 and amps[0] > 1e-6 else float("nan")
        print(f"   a={a:.5f} (a-a0={da:+.4f}) 振幅={['%.5f' % x for x in amps]}  振幅/√(a0-a)={ratio:.4f}")
    # 由 d 预测的振幅：|λ|≈1-(3/2)(a-a0)，r^2 = (3/2)(a0-a)/|d|，原坐标中半长轴 = 2 r σmax([Re q, Im q])
    _, _, A, Bf, Cf = system_at_a0(b)
    d, lam, q = lyap_coeff(A, Bf, Cf)
    sig = np.linalg.svd(np.column_stack([q.real, q.imag]), compute_uv=False)[0]
    print(f"   正规形预测 振幅/√(a0-a) = {2 * sig * math.sqrt(1.5 / abs(d)):.4f}  (d={d:+.6f})")

print("\n[原记录所述两点] b=1.4:")
for a in (0.59, 0.61):
    print(f"   a={a}: 振幅 = {orbit_amp(a, 1.4, 0.05, 0.05):.5f} (初值 0.05,0.05)")


# ---------- D. 原文 L 公式、原文闭式与 d 的数值核对（不依赖 sympy） ----------
print("\n== D. 原文 L 公式代入原文导数 vs 原文闭式 vs -(3/4)b(b+2)，以及 d vs -(3/2)b(b+2) ==")
for b in (0.55, 0.8, 1.4, 1.7, 2.2, 3.2, 4.5):
    _, _, A, Bf, Cf = system_at_a0(b)
    d, _, _ = lyap_coeff(A, Bf, Cf)
    print(f"  b={b}: L公式={paper_L_formula(b):+.12f}  -(3/4)b(b+2)={-0.75 * b * (b + 2):+.12f}  "
          f"L闭式={paper_L_closed(b):+.6f}  d={d:+.10f}  -(3/2)b(b+2)={-1.5 * b * (b + 2):+.10f}")
