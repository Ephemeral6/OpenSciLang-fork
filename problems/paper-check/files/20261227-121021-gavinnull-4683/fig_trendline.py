"""Refined: fit red trend line inside the plot area, calibrate with gridlines.
usage: trendline2.py fig.png y_of_value_hi value_hi y_of_value_lo value_lo"""
import sys, numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
yh, vh, yl, vl = map(float, sys.argv[2:6])
R, G, B = a[..., 0], a[..., 1], a[..., 2]
H, W = R.shape
red = (R > 180) & (G < 140) & (B < 140)
red[: int(H * 0.15)] = False  # legend
ys, xs = np.nonzero(red)
# keep pixels close to the dominant line (two-pass robust fit)
k, c = np.polyfit(xs, ys, 1)
for _ in range(3):
    keep = abs(ys - (k * xs + c)) < 6
    k, c = np.polyfit(xs[keep], ys[keep], 1)
xs2 = xs[keep]
x0, x1 = np.percentile(xs2, 0.1), np.percentile(xs2, 99.9)
val = lambda y: vh + (y - yh) * (vl - vh) / (yl - yh)
print(f"kept {keep.sum()} of {len(xs)} red px; x {x0:.0f}..{x1:.0f}")
print(f"line value at left end = {val(k*x0+c):+.4f}, right end = {val(k*x1+c):+.4f}")
# vertical gridlines for the time axis
grey = (abs(R - G) < 6) & (abs(G - B) < 6) & (R > 225) & (R < 250)
cols = np.nonzero(grey.sum(axis=0) > H * 0.3)[0]
groups = np.split(cols, np.nonzero(np.diff(cols) > 2)[0] + 1)
print("vertical gridline centres:", [round(g.mean()) for g in groups if len(g)])
