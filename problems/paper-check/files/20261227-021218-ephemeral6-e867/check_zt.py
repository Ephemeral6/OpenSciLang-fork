# 图 7c（PF）、7e（ZT）数字化，并与 ZT = PF*T/kappa（kappa 取图 7d 数字化值）比较
import sys, numpy as np
from PIL import Image
from scipy import ndimage as nd
def dots(f):
    a = np.array(Image.open(f).convert('L')); er = nd.binary_erosion(a < 128, np.ones((13, 13)))
    lab, n = nd.label(er); c = nd.center_of_mass(er, lab, range(1, n + 1))
    return sorted((x, y) for y, x in c if not (1250 < x < 1400 and y < 200))   # 去掉图例圆点
# 标定：刻度像素（脚本 calib 段输出）与刻度标签位置目视核对
PF = lambda y: 30 - (y - 102.5) * 25 / (1056.5 - 102.5)        # 30 在 102.5，5 在 1056.5
ZTv = lambda y: 0.7 - (y - 188.5) * 0.4 / (992.5 - 188.5)      # 0.7 在 188.5，0.3 在 992.5
Tc = lambda x: 300 + (x - 223.5) * 250 / (1629.5 - 223.5)
Te = lambda x: 300 + (x - 221.5) * 250 / (1629.5 - 221.5)
kap = {308: 1.245, 332: 1.291, 352: 1.362, 375: 1.451, 423: 1.082, 447: 1.043, 471: 1.098, 495: 1.097, 519: 1.140, 543: 1.160}
c = [(Tc(x), PF(y)) for x, y in dots(sys.argv[1])]
e = [(Te(x), ZTv(y)) for x, y in dots(sys.argv[2])]
print(' T(K)   PF(图7c)  ZT(图7e)  kappa(图7d)  PF*T/kappa   差值')
for (t1, p), (t2, z) in zip(c, e):
    k = min(kap, key=lambda T: abs(T - t1)); zc = p * 1e-4 * t1 / kap[k]
    print(f'{t1:6.1f} {p:8.2f} {z:9.3f} {kap[k]:10.3f} {zc:11.3f} {z - zc:+8.3f}')
