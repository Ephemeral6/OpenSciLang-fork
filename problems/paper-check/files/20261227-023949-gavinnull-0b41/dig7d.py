"""Digitize Fig. 7d of Teknetzi et al., Nanomaterials 2025, 15, 1676.

Input: the embedded raster of Fig. 7d (459 x 342 px), extracted from PDF page 13.
Calibration uses tick-mark pixel positions measured in this image:
  main x: ticks 350/400/450/500 K at x = 124.5/193.5/262.0/330.5
  main left (kappa): 1.8/1.6/1.4/1.2/1.0 at y = 34.5/91.0/148.0/205.0/261.5
  main right (kappa_lat): 0.8/0.7/0.6/0.5/0.4/0.3 at y = 29.5/77.0/124.5/171.5/219.0/266.5
  inset x: 300..550 K (step 50) at x = 248.0/275.5/303.0/330.0/358.0/385.0
  inset y (kappa_el): 1.2/1.0/0.8/0.6 at y = 26.35/53.6/80.95/108.3
Usage: python dig7d.py fig7d.png
"""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as ndi


def fit(pix, val):
    p = np.polyfit(pix, val, 1)
    return lambda v: np.polyval(p, v)


X = fit([124.5, 193.5, 262.0, 330.5], [350, 400, 450, 500])
YK = fit([34.5, 91.0, 148.0, 205.0, 261.5], [1.8, 1.6, 1.4, 1.2, 1.0])
YL = fit([29.5, 77.0, 124.5, 171.5, 219.0, 266.5], [0.8, 0.7, 0.6, 0.5, 0.4, 0.3])
XI = fit([248.0, 275.5, 303.0, 330.0, 358.0, 385.0], [300, 350, 400, 450, 500, 550])
YI = fit([26.35, 53.6, 80.95, 108.3], [1.2, 1.0, 0.8, 0.6])

a = np.asarray(Image.open(sys.argv[1]).convert("L")).astype(float)
dark = a < 128
H, W = a.shape
inset = np.zeros_like(dark); inset[6:137, 243:400] = True
legend = np.zeros_like(dark); legend[6:95, 56:200] = True
plot = np.zeros_like(dark); plot[8:289, 58:398] = True
labels = np.zeros_like(dark); labels[136:156, 240:400] = True  # inset tick labels


def blobs(mask, minsize):
    lab, n = ndi.label(mask)
    out = []
    for i in range(1, n + 1):
        ys, xs = np.nonzero(lab == i)
        if len(xs) >= minsize:
            out.append((xs.mean(), ys.mean(), len(xs)))
    return sorted(out)


# filled markers survive a 3x3 erosion; 1-px lines and text strokes do not
er = ndi.binary_erosion(dark, np.ones((3, 3)))
circ = blobs(er & plot & ~inset & ~legend, 4)
fsq = blobs(er & inset & (np.arange(W)[None, :] > 246) & (np.arange(H)[:, None] < 134), 4)
fsq = [b for b in fsq if b[1] > 30]  # drop the inset legend marker
# open squares: small enclosed white holes inside the main plot
white = a >= 230  # square outlines are anti-aliased grey (~190)
lab, n = ndi.label(white)
holes = []
for i in range(1, n + 1):
    ys, xs = np.nonzero(lab == i)
    if 14 <= len(xs) <= 40 and plot[ys, xs].all() and not inset[ys, xs].any() and not labels[ys, xs].any() and not legend[ys, xs].any():
        holes.append((xs.mean(), ys.mean(), len(xs)))
holes.sort()

print("# filled circles (kappa): x_px y_px n  T  kappa")
for x, y, s in circ:
    print(f"{x:7.2f} {y:7.2f} {s:3d}  {X(x):6.1f}  {YK(y):.4f}")
print("# open squares (kappa_lat): x_px y_px n  T  kappa_lat")
for x, y, s in holes:
    print(f"{x:7.2f} {y:7.2f} {s:3d}  {X(x):6.1f}  {YL(y):.4f}")
print("# inset filled squares (kappa_el): x_px y_px n  T  kappa_el")
for x, y, s in fsq:
    print(f"{x:7.2f} {y:7.2f} {s:3d}  {XI(x):6.1f}  {YI(y):.4f}")
