# 把出版版 PDF 第 13 页的图 7c、7d、7e、7f 以 600 dpi 渲染为 PNG（PyMuPDF）。用法: python render_fig7.py nanomaterials-15-01676.pdf
import sys, pymupdf
p = pymupdf.open(sys.argv[1])[12]
for name, rect in (('c600.png', (81, 76, 285, 241.3)), ('d600.png', (288, 75, 512, 242)), ('e600.png', (81, 241.9, 285, 407.8)), ('f600.png', (300, 250, 500, 400))):
    p.get_pixmap(dpi=600, clip=pymupdf.Rect(*rect)).save(name)
