# 数字化 Ag2Se 论文图 7d（600 dpi 渲染）：κ（实心圆）、κlat（空心方块）、插图 κel（实心方块）
import sys, numpy as np
from PIL import Image
from scipy import ndimage as nd
a = np.array(Image.open(sys.argv[1]).convert('L')); dark = a < 128
# 主图标定（由坐标框和刻度像素测得）
Tx = lambda x: 300 + (x - 231.5) * 250 / (1626.5 - 231.5)
Kl = lambda y: 1.0 + (1068.5 - y) * 0.8 / (1068.5 - 144.5)        # 左轴 1.0..1.8
Kr = lambda y: 0.3 + (1086.5 - y) * 0.5 / (1086.5 - 126.5)        # 右轴 0.3..0.8
# 插图标定
Ti = lambda x: 300 + (x - 1011.5) * 250 / (1567.5 - 1011.5)
Ki = lambda y: 1.2 - (y - 110.5) * 0.6 / (442.5 - 110.5)          # 1.2..0.6
def blobs(mask, minsz):
    lab, n = nd.label(mask); out = []
    for i in range(1, n + 1):
        sz = (lab == i).sum()
        if sz >= minsz:
            cy, cx = nd.center_of_mass(mask, lab, i); out.append((cx, cy, sz))
    return sorted(out)
inset = lambda x, y: (x > 993 and y < 557)
filled = blobs(nd.binary_erosion(dark, np.ones((13, 13))), 20)
dark2 = a < 220
holes = nd.binary_fill_holes(dark2) & ~dark2
# 空心方块内部约 32x20 像素；按内部面积与长宽筛选，排除字母的封闭区域
lab, n = nd.label(holes); hollow = []
for i, sl in enumerate(nd.find_objects(lab), 1):
    h = sl[0].stop - sl[0].start; w = sl[1].stop - sl[1].start; sz = (lab[sl] == i).sum()
    if 14 <= h <= 30 and 14 <= w <= 30 and sz > 0.8 * h * w:
        cy, cx = nd.center_of_mass(holes, lab, i); hollow.append((cx, cy, sz))
hollow.sort()
kap = [(Tx(x), Kl(y)) for x, y, s in filled if not inset(x, y) and x > 240 and not (300 < x < 420 and y < 260)]
kel = [(Ti(x), Ki(y)) for x, y, s in filled if inset(x, y) and not (1300 < x < 1380 and y < 120)]
lat = [(Tx(x), Kr(y), s) for x, y, s in hollow if not inset(x, y) and x > 240 and y < 1175 and not (300 < x < 420 and y < 360)]
print('kappa (circles):'); [print('  T=%.1f K  kappa=%.3f' % p) for p in kap]
print('kappa_el (inset):'); [print('  T=%.1f K  kel=%.3f' % p) for p in kel]
print('kappa_lat (hollow squares):'); [print('  T=%.1f K  klat=%.3f  (px %d)' % p) for p in lat]
