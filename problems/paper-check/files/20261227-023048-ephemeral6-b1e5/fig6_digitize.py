"""Pixel reading of Fig. 6 of Johansson et al., J. Appl. Phys. 131, 063902 (2022).
Input: the 700x644 JPEG 'm_063902_1_f6.jpeg' / '063902_1_f6.jpeg' linked from the AIP full-text page
(not redistributed here). Run: python fig6_digitize.py f6.jpeg
Requires numpy, Pillow. Prints, per pressure, the row groups where a blue horizontal span >= 9 px exists
in a 13-px window around the marker column, converted to Tc with the calibration below.
"""
import sys
import numpy as np
from PIL import Image

im = np.array(Image.open(sys.argv[1]).convert('RGB')).astype(int)
r, g, b = im[..., 0], im[..., 1], im[..., 2]
blue = (b > 150) & (r < 120) & (g < 140) & (b - r > 80)
# x calibration: green FD star centres at -20 GPa (col 99.4) and +25 GPa (col 617.6); 0 GPa at col 329.5
x0, s = 329.5, (617.6 - 99.4) / 45
# y calibration: green FD stars at 0 GPa (41.54 K, row 272.0) and -20 GPa (77.39 K, row 43.4)
k = (272.0 - 43.4) / (77.39 - 41.54)
row0 = 272.0 + 41.54 * k
T = lambda row: (row0 - row) / k
print(f'calibration: Tc = ({row0:.1f} - row)/{k:.3f}')
for p in range(-20, 30, 5):
    xc = int(round(x0 + p * s))
    rows = np.nonzero(blue[:, xc - 6:xc + 7].sum(1) >= 9)[0]
    if len(rows) == 0:
        print(p, 'none')
        continue
    groups = np.split(rows, np.nonzero(np.diff(rows) > 3)[0] + 1)
    print(f'{p:+3d} GPa:', [(int(q[0]), int(q[-1]), round(T((q[0] + q[-1]) / 2), 1)) for q in groups])
