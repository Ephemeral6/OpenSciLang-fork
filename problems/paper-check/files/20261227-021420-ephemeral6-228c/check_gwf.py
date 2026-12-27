# 式 (2)–(5)（第 4 页）按印刷形式实现：WD = arctan(u/v)，WE = 0.5*d*(u^2+v^2)^1.5，min-max 归一化，<wi,wj> 按式 (5)
import numpy as np
def gwf(u, v, d=1.0, quadrant=False):
    u, v = np.asarray(u, float), np.asarray(v, float)
    WD = np.arctan2(u, v) if quadrant else np.arctan(u / v)
    WE = 0.5 * d * np.sqrt(u**2 + v**2)**3
    WEn = (WE - WE.min()) / (WE.max() - WE.min())
    x, y = WEn * np.cos(WD), WEn * np.sin(WD)
    return np.outer(x, x) + np.outer(y, y)
rng = np.random.default_rng(1)
u, v = rng.normal(0, 4, 48), rng.normal(0, 4, 48)
G1, G2 = gwf(u, v, d=1.0), gwf(u, v, d=1.225)
print('d=1.0 与 d=1.225 的 GWF 最大差: %.2e（min-max 归一化消去常数 d）' % np.abs(G1 - G2).max())
Gf = gwf(-u, -v)
print('全部风向反转 (u,v)->(-u,-v)，按 arctan(u/v) 的 GWF 最大差: %.2e' % np.abs(G1 - Gf).max())
Ga, Gb = gwf(u, v, quadrant=True), gwf(-u, -v, quadrant=True)
print('正对照：用 atan2 时，单点反转后的 GWF 是否改变:', end=' ')
u2, v2 = u.copy(), v.copy(); u2[5], v2[5] = -u2[5], -v2[5]
print('arctan: %.2e, atan2: %.2e' % (np.abs(gwf(u, v) - gwf(u2, v2)).max(), np.abs(gwf(u, v, quadrant=True) - gwf(u2, v2, quadrant=True)).max()))
print('arctan(u/v) 时 cos(WD) 最小值 %.3f（全部 ≥0，向量只落在右半平面）' % np.cos(np.arctan(u / v)).min())
