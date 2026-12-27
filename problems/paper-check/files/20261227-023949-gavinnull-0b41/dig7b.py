"""Digitize Fig. 7b (sigma) of Teknetzi et al., Nanomaterials 2025, 15, 1676.

Input: the three embedded raster strips of Fig. 7b on PDF page 12, stacked (1759 x 1365 px).
Calibration from tick pixels measured in this image:
  x: 350/400/450/500 K at x = 552.5/835.5/1118.5/1402.5
  y: 2000/1750/1500/1250/1000/750/500 S/cm at y = 62.5/233.5/405.5/576.5/748.5/919.5/1090.5
Usage: python dig7b.py fig7b.png
"""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

px = np.polyfit([552.5, 835.5, 1118.5, 1402.5], [350, 400, 450, 500], 1)
py = np.polyfit([62.5, 233.5, 405.5, 576.5, 748.5, 919.5, 1090.5],
                [2000, 1750, 1500, 1250, 1000, 750, 500], 1)
a = np.asarray(Image.open(sys.argv[1]).convert("L")).astype(float)
dark = a < 128
mask = np.zeros_like(dark); mask[35:1150, 280:1675] = True
mask[35:200, 1250:1675] = False  # legend
er = ndi.binary_erosion(dark & mask, np.ones((11, 11)))
lab, n = ndi.label(er)
print("# x_px y_px  T  sigma(S/cm)")
for c in sorted(ndi.center_of_mass(er, lab, range(1, n + 1)), key=lambda c: c[1]):
    y, x = c
    print(f"{x:8.1f} {y:8.1f}  {np.polyval(px, x):6.1f}  {np.polyval(py, y):7.1f}")
