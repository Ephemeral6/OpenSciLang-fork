# Independent check of Moodie et al., Energies 2021, 14(9), 2370:
# does any case store more CO2 than the Base Case (BC) in Table 3 / Figure 5?
# Usage: python -I check_table3_fig5.py paper.pdf   (publisher PDF, 14 pages; needs numpy, PyMuPDF)
import sys
import numpy as np
import pymupdf

# Table 3 (PDF p. 9), transcribed from the publisher HTML and cross-checked against the PDF text layer.
# (supercritical, in oil, in water, total), tons
T3 = {
    "BC": (8.98e5, 1.88e6, 2.61e5, 3.04e6), "C1": (1.28e6, 1.24e6, 2.79e5, 2.80e6),
    "C2": (1.37e6, 1.24e6, 3.24e5, 2.94e6), "C3": (1.18e6, 1.41e6, 2.80e5, 2.87e6),
    "C4": (1.35e6, 1.27e6, 2.89e5, 2.90e6), "C5": (1.08e6, 1.63e6, 3.18e5, 3.03e6),
    "C6": (1.16e6, 1.54e6, 2.81e5, 2.99e6), "C7": (1.28e6, 1.48e6, 2.77e5, 3.04e6),
    "C8": (7.30e5, 2.05e6, 2.97e5, 3.08e6), "C9": (9.46e5, 1.89e6, 2.66e5, 3.10e6),
    "C10": (1.03e6, 1.83e6, 2.50e5, 3.11e6), "C11": (5.14e5, 2.22e6, 2.75e5, 3.01e6),
    "C12": (7.27e5, 2.17e6, 2.53e5, 3.15e6), "C13": (7.48e5, 2.06e6, 2.69e5, 3.08e6),
    "C14": (2.84e5, 2.34e6, 2.28e5, 2.85e6), "C15": (5.08e5, 2.43e6, 2.52e5, 3.19e6),
    "C16": (5.77e5, 2.11e6, 2.22e5, 2.91e6),
}
names = list(T3)
bc = T3["BC"]
print("== Table 3 ==")
print("total > BC (printed):", [n for n in names if T3[n][3] > bc[3]])
print("total = BC (printed):", [n for n in names if n != "BC" and T3[n][3] == bc[3]])
s_bc = sum(bc[:3])
print("sum of phases > BC sum:", [n for n in names if sum(T3[n][:3]) > s_bc])
gap = min(T3[n][3] - bc[3] for n in names if T3[n][3] > bc[3])
print(f"smallest positive gap {gap:.3g} t vs worst-case rounding of two 3-s.f. totals 1e4 t")
for i, ph in enumerate(["supercritical", "in oil", "in water", "total"]):
    m = max(names, key=lambda n: T3[n][i])
    print(f"max {ph:13s}: {m} {T3[m][i]:.3g} (BC {bc[i]:.3g})")

print("== Figure 5 (embedded raster on PDF p. 8) ==")
d = pymupdf.open(sys.argv[1])
pix = pymupdf.Pixmap(d, d[7].get_images(full=True)[0][0])
if pix.n - pix.alpha != 3:
    pix = pymupdf.Pixmap(pymupdf.csRGB, pix)
a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3].astype(int)
H, W = a.shape[:2]
r, g, b = a[..., 0], a[..., 1], a[..., 2]
purple = (r > 100) & (r < 160) & (g > 70) & (g < 120) & (b > 140) & (b < 200)
P = purple[: int(H * 0.80)]                      # drop legend row
cols = np.where(P.sum(axis=0) > 20)[0]
groups = np.split(cols, np.where(np.diff(cols) > 1)[0] + 1)
assert len(groups) == 17, len(groups)
tops = [np.where(P[:, c].any(axis=1))[0].min() for c in groups]
bots = [np.where(P[:, c].any(axis=1))[0].max() for c in groups]
grey = (abs(r - g) < 8) & (abs(g - b) < 8) & (r > 170) & (r < 235)
x0, x1 = groups[0][0] - 40, groups[-1][-1] + 5
gl = np.where(grey[:, x0:x1].mean(axis=1) > 0.5)[0]
lines = [np.mean(x) for x in np.split(gl, np.where(np.diff(gl) > 1)[0] + 1)]
# gridlines every 500,000 t from 0 (bottom) to 3,500,000 (top): independent scale
lines = sorted(lines, reverse=True)
yv = np.arange(len(lines)) * 0.5e6
k, y0 = np.polyfit(yv, lines, 1)                 # y = y0 + k*value (k < 0)
print(f"{len(lines)} gridlines, {-k*1e6:.2f} px per 1e6 t, zero line y = {y0:.1f}")
est = [(t - y0) / k for t in tops]
for n, e in zip(names, est):
    print(f"{n:4s} top_y={tops[names.index(n)]:4d} est={e/1e6:6.3f}e6 table={T3[n][3]/1e6:4.2f}e6 diff={(e-T3[n][3])/1e6:+.3f}e6")
print("max |fig - table| =", f"{max(abs(e - T3[n][3]) for n, e in zip(names, est))/1e6:.3f}e6 t")
tbc = tops[0]
print("bars taller than BC by >1 px:", [n for n, t in zip(names, tops) if tbc - t > 1])
print("bars within 1 px of BC:", [n for n, t in zip(names, tops) if n != "BC" and abs(tbc - t) <= 1])
print("ratio C15/BC from figure:", f"{est[names.index('C15')]/est[0]:.4f}", " table:", f"{T3['C15'][3]/bc[3]:.4f}")
