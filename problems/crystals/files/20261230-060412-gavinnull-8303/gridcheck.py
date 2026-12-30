"""Item 3: why the 32x32 midpoint grid of explore.py falls below 16.455.
Evaluates the coupled majorant of explore.py at the adjusted ab57 point,
on the grid alone and with the origin and/or (1/2, 1/2) added as shifts.
Run in the directory of explore.py: python3 gridcheck.py"""
import sys

import numpy as np

sys.argv = ["explore.py", "1", "1", "32", "D"]
import explore as e

x = (1.2042, 1.2042, 0.0, 0.54, 0.5574)
GX0, GY0 = e.GX.copy(), e.GY.copy()


def with_pts(pts):
    gx = np.concatenate([GX0, [p[0] for p in pts]])
    gy = np.concatenate([GY0, [p[1] for p in pts]])
    e.GX, e.GY = gx, gy
    e.layer_vals.__defaults__ = (gx, gy)
    return e.F(x)


base = with_pts([])
v1 = with_pts([(0.0, 0.0)])
v2 = with_pts([(0.5, 0.5)])
v3 = with_pts([(0.0, 0.0), (0.5, 0.5)])
print("grid32 %.9f" % base)
print("+origin %.9f (gain %.9f)" % (v1, v1 - base))
print("+(1/2,1/2) %.9f (gain %.9f)" % (v2, v2 - base))
print("both %.9f" % v3)
