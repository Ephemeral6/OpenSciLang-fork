"""Measure the FWHM of the T=2 K (blue) ZPL in Fig. 5(b) of arXiv:2311.01218v1, p.6.
Usage: python fig5b_width.py ax.pdf"""
import sys, numpy as np, pymupdf
d = pymupdf.open(sys.argv[1]); p = d[5]
dpi = 600
pix = p.get_pixmap(dpi=dpi, clip=pymupdf.Rect(352, 277, 492, 352))
a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3].astype(int)
blue = (a[:, :, 2] > 180) & (a[:, :, 0] < 90) & (a[:, :, 1] < 90)
cols = np.where(blue.any(axis=0))[0]
top = np.array([np.where(blue[:, c])[0].min() for c in cols])
# axis calibration from tick labels: find x of "1.50" and "1.70" labels via text positions
words = p.get_text("words")
xs = {w[4]: (w[0]+w[2])/2 for w in words if w[4] in ("1.50", "1.55", "1.60", "1.65", "1.70") and w[1] > 340}
print("tick label centres (pt):", xs)
ticks = sorted((float(k), v) for k, v in xs.items())
k = np.polyfit([t[1] for t in ticks], [t[0] for t in ticks], 1)   # eV per pt
x_pt = 352 + cols * 72 / dpi
E = np.polyval(k, x_pt)
base = np.median(top[(E < 1.62)])            # baseline (pixel row) left of the peak
peak = top.min(); ipk = np.argmin(top)
half = (base + peak) / 2
above = np.where(top <= half)[0]
fwhm = (E[above.max()] - E[above.min()]) * 1000
print(f"peak at {E[ipk]:.4f} eV, height {base-peak:.0f} px, FWHM = {fwhm:.1f} meV (HWHM {fwhm/2:.1f} meV)")
