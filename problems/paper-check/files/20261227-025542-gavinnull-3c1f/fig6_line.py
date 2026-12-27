"""Fit the blue (QE, mu*=0.01) connecting line segments of Fig. 6 and extrapolate them to
the hidden open squares.  Same calibration as fig6_blue.py:
T = (539 - y)/6.4, P = (x - 330.5)/11.575.
For each column, the blue-pixel row centroid inside a band around the segment is taken;
a straight line is fitted (least squares) and evaluated at the target pressure.
Usage: python fig6_line.py fig6.jpeg
"""
import sys
import numpy as np
from PIL import Image

a = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
r, g, b = a[..., 0], a[..., 1], a[..., 2]
blue = (b > 170) & (r < 110) & (g < 110)
T = lambda y: (539.0 - y) / 6.4
X = lambda P: 330.5 + 11.575 * P

def seg(x0, x1, ya, yb, label, targets):
    xs, ys = [], []
    for x in range(x0, x1 + 1):
        # band follows the straight chord between (x0, ya) and (x1, yb) +- 6 px
        yc = ya + (yb - ya) * (x - x0) / (x1 - x0)
        col = np.nonzero(blue[int(yc) - 6:int(yc) + 7, x])[0]
        if len(col) == 0 or len(col) > 5:   # skip empty and square/marker columns
            continue
        xs.append(x); ys.append(int(yc) - 6 + col.mean())
    xs, ys = np.array(xs), np.array(ys)
    k, c = np.polyfit(xs, ys, 1)
    res = ys - (k * xs + c)
    print(f"{label}: {len(xs)} columns x={xs.min()}-{xs.max()}, slope {k:.4f} px/px, rms {res.std():.2f} px")
    for P in targets:
        y = k * X(P) + c
        # +-1 px in intercept and slope uncertainty propagated crudely
        dy = res.std() / np.sqrt(len(xs)) + abs(X(P) - xs.mean()) * res.std() / (xs.std() * np.sqrt(len(xs)))
        print(f"   at P={P:+d} GPa (x={X(P):.1f}): y={y:.1f} -> T={T(y):.2f} K (+-{dy/6.4:.2f} K from fit scatter)")
    return k, c

# controls: segments between two visible open squares, evaluated at both ends
seg(int(X(-20)) + 8, int(X(-15)) - 8, 137, 188.5, "control -20->-15", [-20, -15])
seg(int(X(-15)) + 8, int(X(-10)) - 8, 188.5, 225, "control -15->-10", [-15, -10])
seg(int(X(15)) + 8, int(X(20)) - 8, 359, 372.5, "control 15->20", [15, 20])
seg(int(X(20)) + 8, int(X(25)) - 8, 372.5, 385, "control 20->25", [20, 25])
# target: -5 -> 0 segment (0 GPa square hidden behind experimental symbols)
seg(int(X(-5)) + 8, int(X(0)) - 8, 268.5, 300, "target -5->0", [-5, 0])
