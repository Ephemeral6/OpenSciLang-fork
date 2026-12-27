# 复核 Teknetzi 等 Nanomaterials 2025, 15, 1676 第 3.2 节的热导拆分与相关数值
# 输入：正文数值（第 11–14 页）与图 7d 数字化值（digitize7d.py 的输出，抄录于下）
e = 1.602176634e-19
L = 1.8e-8                                   # V^2 K^-2，原文第 14 页
def kel(sigma_Scm, T): return L * sigma_Scm * 100 * T   # S/cm -> S/m
print('== 1. 正文数值的维德曼-弗兰兹拆分 ==')
for T, s, k, note in [(310, 1623.7, 1.24, '正对照：应给出下限 0.33'),
                      (423, 750.0, 1.08, '待检点：原文称 kel>56%、klat 上限 0.51')]:
    ke = kel(s, T); print(f'T={T} K sigma={s} S/cm kappa={k}: kel={ke:.4f}  kel/kappa={ke/k*100:.2f}%  klat={k-ke:.4f}   [{note}]')
ke375 = kel(1624, 375); print(f'T=375 K sigma=1624: kel={ke375:.4f}; 若占比 76% 则 kappa={ke375/0.76:.3f}')
print('423 K 达到 56%% 所需: sigma >= %.1f S/cm 或 kappa <= %.4f W/mK' % (0.56*1.08/(L*100*423), kel(750,423)/0.56))
print('\n== 2. 图 7d 数字化值（T, kappa, kel(插图), klat） ==')
dig = [(308, 1.245, 0.900, 0.342), (332, 1.291, 0.960, 0.328), (352, 1.362, 1.017, 0.342),
       (375, 1.451, 1.097, 0.355), (423, 1.082, 0.569, 0.509), (447, 1.043, 0.606, 0.433),
       (471, 1.098, 0.643, 0.451), (495, 1.097, 0.687, 0.408), (519, None, 0.739, 0.401),
       (543, 1.160, 0.797, 0.359)]
for T, k, ke, kl in dig:
    if k is None:
        print(f'T={T}: 圆点被方块遮挡，取 kel+klat={ke+kl:.3f}; kel 占比 {ke/(ke+kl)*100:.1f}%'); continue
    print(f'T={T}: kel+klat={ke+kl:.3f} vs kappa={k:.3f} (闭合差 {ke+kl-k:+.3f});  kel/kappa={ke/k*100:.1f}%')
Lk = (1.5 + __import__('math').exp(-104.8/116)) * 1e-8
print('替代解释：Kim 等经验式 L=1.5+exp(-|S|/116)，S=104.8 uV/K 时 L=%.3e，423 K 占比 %.2f%%' % (Lk, Lk*7.5e4*423/1.08*100))
print('\n== 3. 负对照（错误注入） ==')
print('漏掉 S/cm->S/m 换算: 310 K kel = %.5f W/mK（占比 %.2f%%，明显不符图 7d）' % (L*1623.7*310, L*1623.7*310/1.24*100))
print('用 L0=2.44e-8 代替 1.8e-8: 310 K kel/kappa = %.1f%%（>100%% 则 klat<0）' % (2.44e-8*1.6237e5*310/1.24*100))
print('423 K 若把 sigma 误读为 1624: kel/kappa = %.1f%%' % (kel(1624,423)/1.08*100))
print('\n== 4. 其他数值 ==')
print('Eg = 2 e Smax Tmax = %.4f eV（原文约 0.086）' % (2*122.7e-6*352))
for RH in (0.12, 0.125, 0.1248):
    print(f'RH={RH} cm3/C: n=1/(e RH)={1/(e*RH):.3e} cm-3; mu=sigma(310K)*RH={1623.7*RH:.1f} cm2/Vs')
print('n=5e19: mu = sigma/(n e) = %.1f cm2/Vs（原文 203，300 K）' % (1623.7/(5e19*e)))
sig352 = 24.5e-6/(122.7e-6)**2; k352 = 24.5e-4*352/0.63
print('352 K: sigma=PF/S^2=%.0f S/cm; kappa=PF T/ZT=%.3f; kel=%.3f (%.1f%%), klat=%.3f; 图 7d 352 K kappa 数字化 1.362' % (sig352, k352, kel(sig352,352), kel(sig352,352)/k352*100, k352-kel(sig352,352)))
pf310 = (121.5e-6)**2*1623.7*1e6; print('310 K: PF=%.2f uW/cmK2, ZT=%.3f（图 7e 首点约 0.62）' % (pf310, pf310*1e-4*310/1.24))
