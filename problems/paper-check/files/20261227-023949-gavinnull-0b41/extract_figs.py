"""Extract the embedded rasters of Fig. 7b-7e from the MDPI PDF of Teknetzi et al.,
Nanomaterials 2025, 15, 1676 (https://www.mdpi.com/2079-4991/15/21/1676/pdf, 17 pages).
Image xrefs are those of that PDF file: p.12 strips 442/445/444 = Fig. 7b (stacked top to bottom);
p.13 456 = 7c, 457 = 7d, 455 = 7e.
Usage: python extract_figs.py paper.pdf outdir
"""
import sys
import fitz  # PyMuPDF
from PIL import Image

doc, out = fitz.open(sys.argv[1]), sys.argv[2]


def save(xref, name):
    pix = fitz.Pixmap(doc, xref)
    if pix.n - pix.alpha > 3:
        pix = fitz.Pixmap(fitz.csRGB, pix)
    pix.save(f"{out}/{name}")
    return f"{out}/{name}"


for x, n in [(456, "fig7c.png"), (457, "fig7d.png"), (455, "fig7e.png")]:
    save(x, n)
strips = [Image.open(save(x, f"strip{x}.png")) for x in (442, 445, 444)]
im = Image.new("RGB", (max(s.width for s in strips), sum(s.height for s in strips)), "white")
y = 0
for s in strips:
    im.paste(s, (0, y)); y += s.height
im.save(f"{out}/fig7b.png")
