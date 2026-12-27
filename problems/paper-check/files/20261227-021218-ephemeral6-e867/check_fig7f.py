# 图 7f 柱高（纵轴 0–1.0 与坐标框上下边重合；以 Mi 2014≈0.6、Duan 2016≈0.7 两根柱目视核对）
import sys, numpy as np
from PIL import Image
im = np.array(Image.open(sys.argv[1]).convert('RGB')).astype(int); a = im.mean(axis=2)
dark = a < 100
rows = [i for i in range(a.shape[0]) if dark[i].sum() > a.shape[1] * 0.4]; top, bot = rows[0] + 1.5, rows[-1] - 1.5
blue = im[..., 2] - im[..., 0] > 40
cols = np.where(blue.sum(axis=0) > 20)[0]; groups = []; s = p = cols[0]
for k in cols[1:]:
    if k == p + 1: p = k
    else: groups.append((s, p)); s = p = k
groups.append((s, p))
names = ['Mi 2014', 'Duan 2016', 'Ballikaya 2019', 'Jood 2020', 'Chen 2020', 'Li 2020', 'Huang 2021', 'Chandra 2021', 'Palaporn 2023', 'This work']
bars = [q for q in groups if q[1] - q[0] > 50]
for n, (s0, p0) in zip(names, bars):
    ys = np.where(blue[:, (s0 + p0) // 2])[0]; print(f'{n:14s} ZT = {(bot - ys.min()) / (bot - top):.3f}')
