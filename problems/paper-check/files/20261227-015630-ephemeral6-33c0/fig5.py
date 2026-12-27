# 读图：在 Energies 2021 14 2370 PDF 第 8 页图 5 中测量紫色（CO2 Total）柱顶高度
import sys, pymupdf, numpy as np
d = pymupdf.open(sys.argv[1]); pg = d[7]
pix = pg.get_pixmap(dpi=300)
a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.h, pix.w, pix.n)[:, :, :3].astype(int)
H = a.shape[0]
# 仅取图区（页面上半部分以下）
r, g, b = a[..., 0], a[..., 1], a[..., 2]
purple = (b > 140) & (r > 100) & (r < 170) & (g < 130) & (b - g > 50)
purple[: int(H * 0.40)] = False
purple[int(H * 0.75):] = False
cols = np.where(purple.sum(0) > 20)[0]
# 按连续列分组
groups = np.split(cols, np.where(np.diff(cols) > 2)[0] + 1)
groups = [gp for gp in groups if len(gp) >= 5]
# 基线：0 刻度——取所有柱底部最大行
tops, bots = [], []
for gp in groups:
    rows = np.where(purple[:, gp].any(1))[0]
    tops.append(rows.min()); bots.append(rows.max())
base = int(np.median(bots))
h = np.array([base - t for t in tops], float)
print("柱数", len(groups), "基线行", base)
names = ["BC"] + [f"C{i}" for i in range(1, 17)]
tab = np.array([3.04,2.80,2.94,2.87,2.90,3.03,2.99,3.04,3.08,3.10,3.11,3.01,3.15,3.08,2.85,3.19,2.91])
if len(h) == 17:
    k = (h @ tab) / (h @ h)  # 过原点比例
    est = k * h
    for n, hh, e, t in zip(names, h, est, tab):
        print(f"{n:4s} 高{hh:6.0f}px 估读 {e:5.3f} 表 {t:4.2f} 差 {e-t:+.3f}")
    print("图中最高:", names[int(np.argmax(h))], " BC 排名(高到低):", 1 + int((h > h[0]).sum()))
    print("表最高:", names[int(np.argmax(tab))], " BC 在表中排名:", 1 + int((tab > tab[0]).sum()))
    # 比例检验与负对照：柱高比（与刻度无关）对表值比；把表中 BC 与 C15 互换后应明显失配
    print("C15/BC 柱高比 %.4f，表值比 %.4f" % (h[15]/h[0], tab[15]/tab[0]))
    def maxres(tt):
        kk = (h @ tt) / (h @ h); return np.abs(kk*h - tt).max()
    sw = tab.copy(); sw[0], sw[15] = tab[15], tab[0]
    print("最大残差：原表 %.3f Mt；BC/C15 互换后 %.3f Mt（判据：>0.03 视为失配）" % (maxres(tab), maxres(sw)))
    print("1 像素对应 %.4f Mt" % k)
