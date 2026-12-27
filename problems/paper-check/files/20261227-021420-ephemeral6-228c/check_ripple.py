# 复核 Liu 等 Electronics 2021, 10, 261 第 3.2 节降水灰度编码（第 4–5 页）与图 1b
import sys, numpy as np
from PIL import Image
raw = [8.75, 7.62, 0.31, 0.17, 7.26]          # mm/日，第 5 页
k = 2.18
gray = [int(np.floor(x * k + 0.5)) for x in raw]
print('round(2.18*x) =', gray, '；原文印作 [19 17 10 16]（4 个数）；式 (6) 矩阵第一行 19 ... 17 ... 1 ... 0 ... 16')
print('最大值 116.57*2.18 = %.2f -> %d；255/116.57 = %.4f；116.57*2.19 = %.2f' % (116.57*k, round(116.57*k), 255/116.57, 116.57*2.19))
print('量化分辨率 1/2.18 = %.3f mm/日；x<%.3f mm/日编码为 0' % (1/k, 0.5/k))
print('负对照：若 10 是一个灰度值，对应降水 %.2f–%.2f mm/日，与 5 个输入均不符' % (9.5/k, 10.5/k))
print('时长：1 月 14 日 00:00 至 18 日 04:00 = %d h' % (4*24+4))
# 图 1b：在每个“日”块内取像素灰度，按色条（灰度线性，0 黑、vmax 白）换算
a = np.array(Image.open(sys.argv[1]).convert('L')).astype(float)
x0, x1 = 61, 574                 # 主图横向像素范围（第 300 行灰度跳变处），对应小时 0..100
y0, y1 = 23, 538                 # 主图纵向像素范围（第 300 列灰度跳变处）
hour = lambda h: int(x0 + (h + 0.5) * (x1 - x0) / 100)
row = int(y0 + 2.5 * (y1 - y0) / 100)   # 小时 2 所在行
vals = [a[row, hour(h)] for h in (10, 35, 60, 85, 98)]
vmax = 19.0
print('图 1b 第一行各日块灰度(0-255):', [int(v) for v in vals], '-> 按 vmax=19 换算:', [round(float(v)/255*vmax, 2) for v in vals])
# 检验 R[i,j] = g[max(i,j) 所在日]：沿对角线和第一列取样
ok = 0; tot = 0
for i in range(1, 100, 3):
    for j in range(1, 100, 3):
        d = max(i, j) // 24; exp = gray[d] / vmax * 255
        y = int(y0 + (i + 0.5) * (y1 - y0) / 100); x = hour(j)
        tot += 1; ok += abs(a[y, x] - exp) < 8
print('网格取样 %d 点中 %d 点与 R[i,j]=g[max(i,j)//24] 一致（容差 8 灰度级）' % (tot, ok))
# 负对照：若按 R[i,j]=g[min(i,j)//24] 或按印刷的 4 值序列 [19,17,10,16] 生成，取样一致率应明显下降
for name, f in (('min(i,j)', lambda i, j: gray[min(i, j) // 24]), ('印刷4值', lambda i, j: [19, 17, 10, 16, 16][max(i, j) // 24])):
    ok = tot = 0
    for i in range(1, 100, 3):
        for j in range(1, 100, 3):
            y = int(y0 + (i + 0.5) * (y1 - y0) / 100); x = hour(j); tot += 1; ok += abs(a[y, x] - f(i, j) / vmax * 255) < 8
    print('负对照 %s：%d/%d 点一致' % (name, ok, tot))
