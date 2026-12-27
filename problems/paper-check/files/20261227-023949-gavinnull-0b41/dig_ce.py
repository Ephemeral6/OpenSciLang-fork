"""Digitize filled-circle series in Fig. 7c (PF) and Fig. 7e (ZT) of Teknetzi et al. 2025,
then compare ZT_fig with PF*T/kappa using own Fig. 7d kappa. Embedded rasters from PDF page 13.
Tick pixels measured in the images:
  7c: x 350/400/450/500 K at 124.0/193.5/262.5/331.5; y 30/25/20/15/10/5 at 24.5/71.5/118.5/166.0/213.0/260.0
  7e: x 350/400/450/500 K at 123.5/193.0/262.0/331.5; y 0.7/0.6/0.5/0.4/0.3 at 45.5/95.0/145.0/194.5/244.5
Usage: python dig_ce.py fig7c.png fig7e.png
"""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as ndi


def series(path, xt, xv, yt, yv):
    px, py = np.polyfit(xt, xv, 1), np.polyfit(yt, yv, 1)
    d = np.asarray(Image.open(path).convert("L")) < 128
    m = np.zeros_like(d); m[8:286, 58:399] = True; m[8:70, 280:399] = False  # drop legend
    er = ndi.binary_erosion(d & m, np.ones((3, 3)))
    lab, n = ndi.label(er)
    cs = ndi.center_of_mass(er, lab, range(1, n + 1))
    return [(np.polyval(px, x), np.polyval(py, y)) for y, x in sorted(cs, key=lambda c: c[1])]


pf = series(sys.argv[1], [124.0, 193.5, 262.5, 331.5], [350, 400, 450, 500],
            [24.5, 71.5, 118.5, 166.0, 213.0, 260.0], [30, 25, 20, 15, 10, 5])
zt = series(sys.argv[2], [123.5, 193.0, 262.0, 331.5], [350, 400, 450, 500],
            [45.5, 95.0, 145.0, 194.5, 244.5], [0.7, 0.6, 0.5, 0.4, 0.3])
kap = [1.2433, 1.2895, 1.3605, 1.4506, 1.0801, 1.0411, 1.0958, 1.0954, 1.1412, 1.1588]  # dig7d (519 K: kel+klat)
print("   T     PF(uW/cm/K2)  kappa   ZT=PF*T/k   ZT_fig   diff")
for (t, p), (t2, z), k in zip(pf, zt, kap):
    c = p * 1e-4 * t / k
    print(f"  {t:6.1f} {p:8.3f}    {k:.4f}   {c:.4f}     {z:.4f}  {z - c:+.4f}")
S, s, k = 121.5e-6, 1623.7e2, 1.24  # text, 310 K
print(f"text 310 K: PF={S * S * s * 1e4 * 1e2 / 1e2:.3f} uW/cm/K2 -> ZT={S * S * s * 310 / k:.4f}")
