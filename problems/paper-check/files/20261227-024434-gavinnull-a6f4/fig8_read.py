"""Read Fig. 8 of Zeidan et al., Water 2024, 16, 3492 (embedded JPEG, page 7, xref 297).

Usage: python -I fig8_read.py fig8.jpeg
Needs NumPy and Pillow. The image is not distributed; extract it from the PDF.
"""
import sys
import numpy as np
from PIL import Image

img = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
H, W, _ = img.shape
R, G, B = img[..., 0], img[..., 1], img[..., 2]
print(f"image {W}x{H}")

# --- grid lines: light gray, R~G~B in [190,235] ---
gray = (abs(R - G) < 12) & (abs(G - B) < 12) & (R > 185) & (R < 240)


def line_centres(counts, thresh):
    idx = np.where(counts > thresh)[0]
    groups, cur = [], [idx[0]]
    for i in idx[1:]:
        if i - cur[-1] <= 2:
            cur.append(i)
        else:
            groups.append(cur)
            cur = [i]
    groups.append(cur)
    return [float(np.average(g, weights=counts[g])) for g in groups]


cols = line_centres(gray.sum(axis=0), 0.4 * H)
# horizontal lines: count only right of 2.2 s (no oscillating curves there) and drop the
# anti-aliased fringe of the flat blue steady-state line, which is not a grid line
xr0 = int(cols[2] + 0.2 * (cols[3] - cols[2]))
bluish = (B - R > 40)[:, xr0:]
rows = line_centres(gray[:, xr0:].sum(axis=1), 0.5 * (W - xr0) * 0.6)
rows = [r for r in rows if bluish[int(round(r)) - 4:int(round(r)) + 5].sum() < 0.2 * (W - xr0)]
print("horizontal grid rows (px):", [round(r, 2) for r in rows])
print("vertical grid cols (px):", [round(c, 2) for c in cols])
assert len(rows) == 6 and len(cols) == 6, "expected 6+6 grid lines"

pv = np.array([10, 8, 6, 4, 2, 0], float)  # top to bottom
tv = np.array([0, 1, 2, 3, 4, 5], float)
ky, cy = np.polyfit(rows, pv, 1)
kx, cx = np.polyfit(cols, tv, 1)
res_p = np.max(abs(np.polyval([ky, cy], rows) - pv))
res_t = np.max(abs(np.polyval([kx, cx], cols) - tv))
print(f"calibration: {-ky:.5f} bar/px, {kx:.5f} s/px; max residual {res_p:.4f} bar, {res_t:.5f} s")
P = lambda y: ky * y + cy
T = lambda x: kx * x + cx

# --- curve colours ---
orange = (R > 200) & (G > 90) & (G < 190) & (B < 110) & (R - B > 120)
blue = (B > 150) & (B - R > 70) & (R < 140)

x0, x5 = int(round(cols[0])), int(round(cols[-1]))
plot = np.zeros_like(orange)
plot[int(rows[0]) - 2:int(rows[-1]) + 3, x0:x5 + 1] = True
orange &= plot
blue &= plot

# steady state: blue line centre, 3.0-4.9 s
xs = [x for x in range(x0, x5 + 1) if 3.0 <= T(x) <= 4.9]
cent, thick = [], []
for x in xs:
    ys = np.where(blue[:, x])[0]
    if len(ys):
        cent.append(ys.mean())
        thick.append(ys.max() - ys.min() + 1)
p_ss = P(np.median(cent))
w = float(np.median(thick))
half = (w / 2) * (-ky)
print(f"steady state (3.0-4.9 s, blue centre median): {p_ss:.3f} bar")
print(f"line thickness {w:.0f} px -> half width {half:.3f} bar")

# pipe extrema in 0-0.3 s
xw = [x for x in range(x0, x5 + 1) if 0 <= T(x) <= 0.3]
top = [(np.where(orange[:, x])[0].min(), x) for x in xw if orange[:, x].any()]
bot = [(np.where(orange[:, x])[0].max(), x) for x in xw if orange[:, x].any()]
yt, xt = min(top)
yb, xb = max(bot)
pmax_edge, pmin_edge = P(yt), P(yb)
pmax, pmin = pmax_edge - half, pmin_edge + half
print(f"Pipe max outer edge {pmax_edge:.3f} bar at t={T(xt):.4f} s -> centre {pmax:.3f} bar")
print(f"Pipe min outer edge {pmin_edge:.3f} bar at t={T(xb):.4f} s -> centre {pmin:.3f} bar")
print(f"rise  (centre) {pmax - p_ss:.3f} bar; rise (edge, no width correction) {pmax_edge - p_ss:.3f} bar")
print(f"drop  (centre) {p_ss - pmin:.3f} bar")


# peak spacing from upper-edge local maxima (above steady state)
def peaks(mask, tmax):
    xr = [x for x in range(x0, x5 + 1) if 0 <= T(x) <= tmax]
    yv = np.array([P(np.where(mask[:, x])[0].min()) if mask[:, x].any() else np.nan for x in xr])
    tv_ = np.array([T(x) for x in xr])
    pk = []
    for i in range(len(yv)):
        seg = yv[max(0, i - 3):i + 4]
        if np.isnan(yv[i]) or yv[i] < np.nanmax(seg) or yv[i] < p_ss + 0.25:
            continue
        # flat-topped crest: take the centre of the run within 1.5 px of the crest
        j0 = j1 = i
        while j0 > 0 and yv[j0 - 1] >= yv[i] + 1.5 * ky:
            j0 -= 1
        while j1 < len(yv) - 1 and yv[j1 + 1] >= yv[i] + 1.5 * ky:
            j1 += 1
        tc = 0.5 * (tv_[j0] + tv_[j1])
        if pk and tc - pk[-1][0] < 0.02:
            continue
        pk.append((tc, yv[i]))
    return pk


for name, m, tmax in (("Pipe", orange, 0.8), ("TV", blue, 1.2)):
    pk = peaks(m, tmax)
    d = np.diff([p[0] for p in pk])
    print(f"{name}: {len(pk)} peaks; first times {[round(p[0], 4) for p in pk[:6]]}")
    print(f"{name}: median peak spacing {np.median(d):.4f} s (n={len(d)})")
