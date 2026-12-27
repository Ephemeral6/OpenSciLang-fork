# Essig, McDermott, Yu & Zhong, PRL 123, 121102 (2019)（arXiv:1809.01144v2）数值复算。只依赖标准库。
import math
G   = 4.300917e-6        # kpc (km/s)^2 / Msun
KPC = 3.0856776e21       # cm
MSUN= 1.98841e33         # g
GYR = 3.15576e16         # s
C   = 299792.458         # km/s
G_CGS = 6.67430e-8

def t0_gyr(rho):          # t0 = (4 pi G rho_s)^(-1/2)，天文单位制
    return 1/math.sqrt(4*math.pi*G*rho) * KPC/1e5 / GYR   # kpc/(km/s) -> s
def t0_gyr_cgs(rho):      # 正对照：cgs 制独立换算
    rho_cgs = rho*MSUN/KPC**3
    return 1/math.sqrt(4*math.pi*G_CGS*rho_cgs)/GYR
def sighat(rs, rho, sm):  # sigma_hat = (sigma/m) rho_s r_s，sm 单位 cm^2/g
    return sm * rho*MSUN/KPC**3 * rs*KPC
def tc_eq3(rs, rho, sm, beta=0.60, four_pi=True):
    t0 = t0_gyr(rho) if four_pi else 1/math.sqrt(G*rho)*KPC/1e5/GYR
    return 150/beta/sighat(rs, rho, sm)*t0
def nuhat(nu, rs, rho):
    return nu/math.sqrt(4*math.pi*G*rho*rs**2)

print("== 1. 式(3) 与相关数值 ==")
F = (6.5, 1.28e7); P = (2.7, 1.73e7)
print("F583-1 t0 = %.4f Gyr（cgs 正对照 %.4f Gyr）" % (t0_gyr(F[1]), t0_gyr_cgs(F[1])))
print("F583-1 sigma_hat(3 cm2/g) = %.4f；sigma_hat=0.1 对应 sigma/m = %.3f cm2/g（原文 5.8）" % (sighat(*F,3), 0.1/sighat(*F,1)))
for b in (0.45, 0.60, 0.75):
    print("F583-1 t_c(beta=%.2f) = %.1f Gyr" % (b, tc_eq3(*F, 3, b)))
print("原文：1.7e2 Gyr（beta=0.60）；补充材料 Table III 1.7e2，Fig.8(a)/正文 173 Gyr（流体模拟）")
for sm, rep in ((10, 80), (50, 16)):
    print("Pippin t_c(sigma/m=%d, beta=0.60) = %.2f Gyr（原文 %d）" % (sm, tc_eq3(*P, sm), rep))
for nu, rep in ((13, "0.075"), (60, "0.3 / 0.35"), (135, "0.78")):
    print("nu_loss=%d km/s -> nu_hat = %.4f（原文 %s）" % (nu, nuhat(nu, *F), rep))

print("\n== 2. 基准点 t_c' = xi * t_c ==")
bm = [("b", 0.049, "8.5", "8.5"), ("c", 0.043, "7.6", "7.6"), ("d", 0.035, "6.3", "5.9"), ("e", 1e-3, "0.2", "0.22")]
print("点  xi     xi*170  xi*173  xi*178.3  正文  TableIII")
tc = tc_eq3(*F, 3)
for n, xi, txt, tab in bm:
    print("%s  %.3f  %6.3f  %6.3f  %6.3f   %s   %s" % (n, xi, xi*170, xi*173, xi*tc, txt, tab))

print("\n== 3. 原子暗物质 nu_loss ==")
R = 1e-4
print("sqrt(3/4)*(E_hf/E0)*c = %.3f km/s（原文约 27）" % (math.sqrt(0.75)*R*C))
# 按 Boddy et al. 2016 (arXiv:1609.03592) 约定：E0 = alpha^2 mu（原子能量单位，结合能 = E0/2），
# E_hf/E0 = (2/3) g_e g_p alpha^2 / f(R)，f(R)=R+2+1/R，g_e=g_p=2。数值构造：取 alpha，反解 R=m_p/m_e 使 E_hf/E0=1e-4。
def atomic(alpha, mH_GeV=30.0, ratio=R):
    # ratio = E_hf/(alpha^2 mu)，按 Boddy 约定即 E_hf/E0
    gegp = 4.0
    target = (2/3)*gegp*alpha**2/ratio                       # = f(R) = R + 2 + 1/R
    Rr = (target - 2 + math.sqrt((target-2)**2 - 4))/2
    me = mH_GeV/(1+Rr); mp = mH_GeV - me                     # 忽略结合能
    mu = me*mp/(me+mp)
    Ehf = ratio*alpha**2*mu
    return Rr, math.sqrt(2*Ehf/mp)*C, math.sqrt(2*Ehf/mH_GeV)*C
for a in (0.02, 0.05, 0.08):
    Rr, v, vh = atomic(a)
    print("alpha=%.2f：m_p/m_e=%.4g，sqrt(2E_hf/m_p)=%.3f km/s，以 m_H 代 m_p 为 %.3f km/s" % (a, Rr, v, vh))
# 负对照：若把原文 "E_hf/E0 = 1e-4" 中的 E0 理解为结合能 alpha^2 mu/2，则 E_hf/(alpha^2 mu) = 0.5e-4
Rr, vb, vbh = atomic(0.05, ratio=0.5*R)
print("负对照（E0 取结合能）：alpha=0.05 时 sqrt(2E_hf/m_H) = %.3f km/s；解析值 sqrt(3/16)*1e-4*c = %.3f km/s" % (vbh, math.sqrt(3/16)*R*C))
print("Boddy 2016 文中：E_hf=1e-3 E0 时冷却只在 v_rms>260 km/s 发生；sqrt(3/4)*1e-3*c = %.1f km/s" % (math.sqrt(0.75)*1e-3*C))

print("\n== 4. t_c 对 c200 的标度（固定 M200） ==")
f = lambda c: math.log(1+c) - c/(1+c)
for c in (6, 10, 13.9, 17):
    dlnf = (math.log(f(c*1.001))-math.log(f(c/1.001)))/(2*math.log(1.001))
    print("c200=%5.1f：局部指数 d ln t_c / d ln c = %.3f（原文 -7/2 = -3.5）" % (c, -3.5 + 1.5*dlnf))

print("\n== 5. 负对照（错误注入）：判据 |复算/原文 - 1| <= 6% ==")
def ok(x, ref): return abs(x/ref-1) <= 0.06
cases = [("原式 F583-1", tc_eq3(*F,3), 170), ("注入：漏掉 4pi", tc_eq3(*F,3,four_pi=False), 170),
         ("注入：beta=0.45", tc_eq3(*F,3,0.45), 170), ("注入：r_s 用 6.5 pc 误作 kpc 的 1/1000", tc_eq3(0.0065,F[1],3), 170),
         ("原式 Pippin 10", tc_eq3(*P,10), 80), ("原式 Pippin 50", tc_eq3(*P,50), 16)]
for n, x, ref in cases:
    print("%-32s %10.4g vs %g -> %s" % (n, x, ref, "相符" if ok(x,ref) else "不符"))

print("\n== 6. 补充材料 Table II：F583-1 由 M200=8e10 Msun、c200=13.9 反推 r_s、rho_s ==")
for h in (0.67, 0.70):
    rhoc = 3*(0.1*h)**2/(8*math.pi*G)            # H0 = 0.1h km/s/kpc
    r200 = (3*8e10/(4*math.pi*200*rhoc))**(1/3)
    c = 13.9; rs = r200/c; rhos = 200*rhoc/3*c**3/f(c)
    print("h=%.2f：r_s=%.3f kpc（表 6.5），rho_s=%.4g Msun/kpc3（表 1.28e7）" % (h, rs, rhos))
