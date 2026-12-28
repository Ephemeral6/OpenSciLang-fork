# Pixel measurements on figures extracted from the paper PDF (Fig. 14 p.54, Fig. 2 p.47).
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as nd

# ---- Fig. 14: marker centres, axis calibration from the plot-area axis lines
a = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
H, W, _ = a.shape
def mask(rgb, tol=40):
    return (np.abs(a - np.array(rgb)).sum(axis=2) < tol)
gray = (np.abs(a[:, :, 0] - a[:, :, 1]) < 8) & (np.abs(a[:, :, 1] - a[:, :, 2]) < 8) & (a[:, :, 0] < 200)
rows = gray.sum(axis=1); cols = gray.sum(axis=0)
y0 = int(np.argmax(rows))                                # x-axis line row
xs = np.where(gray[y0])[0]; xr = xs.max(); xl = int(np.argmax(cols))  # y-axis line column = 10 m/s
ys = np.where(gray[:, xl])[0]; yt = ys.min()            # y-axis line top: 300 rpm
print("Fig14 axis px: x %d..%d (10..16 m/s), y %d..%d (0..300 rpm)" % (xl, xr, y0, yt))
for name, rgb in (("type1 blue", (68, 114, 196)), ("type2 orange", (237, 125, 49))):
    m = mask(rgb)
    core = nd.binary_erosion(m, structure=np.ones((7, 7)))   # markers are thicker than the lines
    lab, n = nd.label(core)
    cs = sorted(nd.center_of_mass(core, lab, range(1, n + 1)), key=lambda t: t[1])
    pts = []
    for cy, cx in cs:
        if cx > 0.62 * W and 0.5 * H < cy < 0.85 * H:   # skip legend markers
            continue
        v = 10 + 6 * (cx - xl) / (xr - xl)
        rpm = 300 * (y0 - cy) / (y0 - yt)
        pts.append((round(float(v), 2), round(float(rpm), 1)))
    print("  %s points (v m/s, rpm):" % name, pts)

# ---- Fig. 2: blade positions (front view left half, top view right half)
b = np.asarray(Image.open(sys.argv[2]).convert("RGB")).astype(int)
R_, G_, B_ = b[:, :, 0], b[:, :, 1], b[:, :, 2]
blue = (B_ > 150) & (B_ - R_ > 60)
red = (R_ > 120) & (R_ - G_ > 40) & (R_ - B_ > 40)
Wb = b.shape[1]; split = 340
def blobs(m, minsize):
    lab, n = nd.label(m)
    out = []
    for i in range(1, n + 1):
        s = (lab == i).sum()
        if s >= minsize:
            cy, cx = nd.center_of_mass(lab == i)
            out.append((round(float(cx), 1), round(float(cy), 1), int(s)))
    return out
fb = blobs(blue[:, :split], 300); fr = blobs(red[:, :split], 300)
print("Fig2 front view blue blobs (cx, cy, area):", fb)
print("Fig2 front view red blobs:", fr)
tb = blobs(blue[:, split:], 100); tr = blobs(red[:, split:], 100)
print("Fig2 top view blue blobs (cx offset by %d):" % split, tb)
print("Fig2 top view red blobs:", tr)
# radius ratios (inner red / outer blue blades)
print("front view: red half-span / blue half-span = %.3f" % ((fr[1][0] - fr[0][0]) / (fb[2][0] - fb[0][0])))
cx = sum(t[0] for t in tb) / 3; cy = sum(t[1] for t in tb) / 3
db = [np.hypot(t[0] - cx, t[1] - cy) for t in tb]; dr = [np.hypot(t[0] - cx, t[1] - cy) for t in tr]
print("top view: blue distances", [round(float(d), 1) for d in db], "red", [round(float(d), 1) for d in dr],
      "mean ratio %.3f" % (sum(dr) / sum(db)))
