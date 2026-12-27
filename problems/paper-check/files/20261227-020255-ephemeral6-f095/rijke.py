# Liang et al., Aerospace 2022, 9, 593 §2.2/§4.1：Rijke 管无热源基频（原文 74 Hz）独立复算，以及式 (8) 前 Q̄ 的量纲检查。
# 方法：一维 Helmholtz 方程 d/dx( (1/rho) dp/dx ) + omega^2/(rho c^2) p = 0（等压，rho ∝ 1/T，gamma p = rho c^2 为常数）
# 等价于 d/dx( T dp/dx ) + (omega^2/(gamma R)) p = 0。用 RK4 打靶 + 二分求 p(L)=0（或 dp/dx=0）的最低根。只用标准库。
import math
GAMMA, RGAS = 1.4, 287.05

def T_profile(x, L, xf, w, T1, T2, ramp=True):
    if not ramp:  # 无厚度阶跃
        return T1 if x < xf else T2
    a, b = xf - w/2, xf + w/2
    if x <= a: return T1
    if x >= b: return T2
    return T1 + (T2 - T1)*(x - a)/w

def shoot(f, L=3.0, xf=0.75, w=0.02, T1=300.0, T2=700.0, inlet="open", ramp=True, n=6000):
    """返回出口端残差：出口开口时为 p(L)。状态 y=(p, g)，g = T dp/dx。"""
    k2 = (2*math.pi*f)**2/(GAMMA*RGAS)
    # 入口：开口 p=0, g=1；闭口 dp/dx=0 → p=1, g=0
    p, g = (0.0, 1.0) if inlet == "open" else (1.0, 0.0)
    h = L/n
    def deriv(x, p, g):
        return g/T_profile(x, L, xf, w, T1, T2, ramp), -k2*p
    x = 0.0
    for _ in range(n):
        d1 = deriv(x, p, g); d2 = deriv(x+h/2, p+h/2*d1[0], g+h/2*d1[1])
        d3 = deriv(x+h/2, p+h/2*d2[0], g+h/2*d2[1]); d4 = deriv(x+h, p+h*d3[0], g+h*d3[1])
        p += h/6*(d1[0]+2*d2[0]+2*d3[0]+d4[0]); g += h/6*(d1[1]+2*d2[1]+2*d3[1]+d4[1]); x += h
    return p

def lowest_root(fun, fmin=5.0, fmax=400.0, df=1.0, nroots=1):
    roots, f0, r0 = [], fmin, fun(fmin)
    f = fmin + df
    while f <= fmax and len(roots) < nroots:
        r = fun(f)
        if r0*r < 0:
            a, b, ra = f0, f, r0
            for _ in range(50):
                m = (a+b)/2; rm = fun(m)
                if ra*rm <= 0: b = m
                else: a, ra = m, rm
            roots.append((a+b)/2)
        f0, r0 = f, r; f += df
    return roots

c = lambda T: math.sqrt(GAMMA*RGAS*T)
print("声速：c(300 K) = %.2f m/s，c(700 K) = %.2f m/s" % (c(300), c(700)))
print("\n== 正对照：均匀温度开-开管，解析 c/(2L) ==")
for T in (300.0, 700.0):
    num = lowest_root(lambda f: shoot(f, T1=T, T2=T))[0]
    print("T=%d K：数值 %.3f Hz，解析 %.3f Hz" % (T, num, c(T)/6.0))

print("\n== 原文设定：L=3 m，开-开，火焰在 L/4，宽 0.02 m，300/700 K ==")
r = lowest_root(lambda f: shoot(f), nroots=3)
print("线性过渡层：前三阶 %s Hz" % ", ".join("%.2f" % v for v in r))
print("无厚度阶跃：基频 %.2f Hz" % lowest_root(lambda f: shoot(f, ramp=False))[0])
# 阶跃情形的解析色散关系：sqrt(T1) cot(w a/c1) + sqrt(T2) cot(w b/c2) = 0 —— 作为第二种独立方法
def disp(f, a=0.75, b=2.25, T1=300.0, T2=700.0):
    w = 2*math.pi*f
    return math.sqrt(T1)/math.tan(w*a/c(T1)) + math.sqrt(T2)/math.tan(w*b/c(T2))
print("阶跃解析色散关系：基频 %.2f Hz" % lowest_root(disp, fmin=30, fmax=110, df=0.5)[0])
for R in (287.0, 287.05):
    RGAS = R
    print("R=%.2f：基频 %.2f Hz" % (R, lowest_root(lambda f: shoot(f))[0]))
RGAS = 287.05
for xf in (0.70, 0.74, 0.76, 0.80):
    print("火焰位置 x=%.2f m：%.2f Hz" % (xf, lowest_root(lambda f: shoot(f, xf=xf))[0]))

print("\n== 负对照（错误注入）：判据 |f - 74| <= 0.5 Hz（原文两位有效数字的舍入区间） ==")
cases = {
 "原设定": lambda f: shoot(f),
 "注入：入口闭口（闭-开）": lambda f: shoot(f, inlet="closed"),
 "注入：火焰放在 3L/4": lambda f: shoot(f, xf=2.25),
 "注入：温度互换（700→300）": lambda f: shoot(f, T1=700.0, T2=300.0),
 "注入：全管 300 K": lambda f: shoot(f, T2=300.0),
 "注入：管长 3.0→2.8 m": lambda f: shoot(f, L=2.8, xf=0.7),
}
for k, fun in cases.items():
    v = lowest_root(fun)[0]
    print("%-26s %7.2f Hz -> %s" % (k, v, "相符" if abs(v-74) <= 0.5 else "不符"))

print("\n== 式 (8) 前 Q̄ 的量纲 ==")
p1, u1, T1, T2, w, rad = 101325.0, 1.0, 300.0, 700.0, 0.02, 0.1
flux = GAMMA/(GAMMA-1)*p1*u1*(T2/T1-1)          # = rho1 u1 cp (T2-T1)，单位 W/m^2
A = math.pi*rad**2; Vf = A*w
rho1 = p1/(RGAS*T1); cp = GAMMA*RGAS/(GAMMA-1)
print("rho1 u1 cp (T2-T1) = %.1f W/m^2；gamma/(gamma-1) p1 u1 (T2/T1-1) = %.1f W/m^2（两式等价）" % (rho1*u1*cp*(T2-T1), flux))
print("按原文 q̄ = Q̄/V_f（Q̄ 取上式）：%.4g，单位 W/m^5（与 q 为单位体积放热率 W/m^3 不符）" % (flux/Vf))
print("乘以截面积 A=%.5f m^2 后：Q̄ = %.2f W，q̄ = Q̄/V_f = %.4g W/m^3 = 通量/火焰宽度 %.4g" % (A, flux*A, flux*A/Vf, flux/w))
print("两种写法数值之比 = 1/A = %.2f" % (1/A))
