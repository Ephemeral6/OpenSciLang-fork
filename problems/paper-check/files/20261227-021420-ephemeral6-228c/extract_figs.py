# 从出版版 PDF 取出内嵌位图：第 5 页图 1b、第 10 页图 8（MAE、MSE 两幅）。用法: python extract_figs.py electronics-10-00261.pdf
import sys, pymupdf
d = pymupdf.open(sys.argv[1])
want = {(5, 1): 'fig1b.png', (10, 0): 'fig8_mae.png', (10, 1): 'fig8_mse.png'}   # (页码, 该页第几幅图)
for (pg, k), name in want.items():
    xref = d[pg - 1].get_images(full=True)[k][0]
    pix = pymupdf.Pixmap(d, xref)
    if pix.n - pix.alpha > 3: pix = pymupdf.Pixmap(pymupdf.csRGB, pix)
    pix.save(name); print(name, pix.width, pix.height)
