# 数字化 Liu 等 Electronics 2021, 10, 261 图 8（MDPI 出版版 PDF 第 10 页内嵌位图）的柱高，
# 复算表 3 的均值、方差，以及图中各风机降幅标注。用法: python check_fig8.py MAE图.png MSE图.png
import sys, numpy as np
from PIL import Image
def bars(f, y0, y_per_unit, faint_ok):
    im = np.array(Image.open(f).convert('RGB')).astype(int); r, g, b = im[..., 0], im[..., 1], im[..., 2]
    faint = (r >= 225) & (r - b >= 20) & (g <= 242)          # 被半透明图例框盖住的橙色柱（MAE 图风机 10）
    out = {}
    for name, m in (('blue', (b - r > 60) & (b > 120)), ('orange', (r > 200) & (g > 100) & (g < 190) & (b < 110))):
        cols = np.where(m.sum(axis=0) > 15)[0]; groups = []; s = p = cols[0]
        for k in cols[1:]:
            if k == p + 1: p = k
            else: groups.append((s, p)); s = p = k
        groups.append((s, p)); groups = [q for q in groups if q[1] - q[0] > 10]
        vals = []
        for s0, p0 in groups:
            tops = []
            for cc in range(s0 + 3, p0 - 2):
                ys = np.where(m[60:, cc])[0] + 60          # 排除顶部图例
                if not len(ys): continue
                # 柱顶：自上而下第一个其下 5 px 全为柱色的位置（排除折线、文字的零星抗锯齿像素）
                col = m[:, cc].astype(int); y = None
                for yy in ys:
                    if col[yy:yy + 5].sum() >= 5: y = yy; break
                if y is None: continue
                if name == 'orange' and faint_ok:   # 仅 MAE 图有柱被图例框遮挡；MSE 图中折线的抗锯齿像素会被误认
                    while y > 60 and faint[y - 1, cc]: y -= 1
                tops.append(y)
            vals.append((y0 - (np.median(tops) - 0.5)) / y_per_unit)
        out[name] = vals
    return out
# 纵轴标定：MAE 图网格线 0.16..0.02 在 y=92..603.5（每 0.02 为 73.07 px），0 在 677；MSE 图 0.06..0.01 在 172..620，0 在 709
mae = bars(sys.argv[1], 677.0, 73.07 / 0.02, True)
mse = bars(sys.argv[2], 709.0, 89.4 / 0.01, False)
lab_mae = [12.04, 8.33, 28.38, 31.16, 22.47, 27.40, 16.54, 0.21, 16.75, 29.09]
lab_mse = [50.29, 46.27, 63.94, 66.67, 59.38, 61.93, 56.16, 4.37, 51.76, 63.86]
for name, d, lab, tab in (('MAE', mae, lab_mae, (0.09551, 0.00012, 0.12097, 0.00064)),
                          ('MSE', mse, lab_mse, (0.01877, 0.00001, 0.04356, 0.00024))):
    w, wo = np.array(d['blue']), np.array(d['orange'])
    print(f'== {name}（{len(w)} / {len(wo)} 根柱） ==')
    for i, (a, c) in enumerate(zip(w, wo), 1):
        print(f'  风机{i:2d}: 有={a:.4f} 无={c:.4f} 降幅={(c-a)/c*100:6.2f}%  图标注 {lab[i-1]:5.2f}%  差 {(c-a)/c*100-lab[i-1]:+.2f}')
    print(f'  均值 有={w.mean():.5f}（表3 {tab[0]}）  无={wo.mean():.5f}（表3 {tab[2]}）  差={wo.mean()-w.mean():.5f}（正文 {tab[2]-tab[0]:.5f}）')
    print(f'  总体方差 有={w.var():.6f} 无={wo.var():.6f}; 样本方差 有={w.var(ddof=1):.6f} 无={wo.var(ddof=1):.6f}（表3 {tab[1]}, {tab[3]}）')
    print(f'  降幅标注的算术平均 {np.mean(lab):.2f}%；1-均值比 = {(1-tab[0]/tab[2])*100:.2f}%（表3）')
# 负对照：把一根柱改高 10%，均值与方差应偏离表 3
w = np.array(mae['orange']); w2 = w.copy(); w2[3] *= 1.10
print(f'\n负对照：MAE 无编码风机 4 柱高 +10% 后均值 {w2.mean():.5f}、总体方差 {w2.var():.6f}（表 3 为 0.12097、0.00064）')
