"""Read bar tops in Figure 9 of Jurczyk et al. (2020), Remote Sens. 12:1709, p.16.
Calibration: the horizontal gridlines (0, 0.1, ..., top) are located in a bar-free pixel
column next to the y axis and fitted linearly (value vs. row).  Bars: located along a row
just above the zero line, split at gaps/colour changes; each bar's top is the upper end of the
contiguous run of bar pixels in its central column.
Input: the embedded page-16 bitmap (PyMuPDF xref 336, 1188x267 RGB) saved as PNG.
Run: python fig9_gridline_read.py fig9.png      (needs numpy, Pillow)
"""
import sys
import numpy as np
from PIL import Image

a = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
H, W, _ = a.shape
# name: (grid column, x range of plot, value step)
PANELS = {"CC": (38, (30, 520), 0.1), "RRSE": (648, (640, 1118), 0.1)}
MONTHS = ["Dec 2018", "Apr 2019", "Jul 2019"]
LABELS = ["Gint", "Rraw", "R", "S", "GRS"]


def bar(px):
    return px[2] - px[0] > 25


res = {}
for name, (gx, (x0, x1), step) in PANELS.items():
    col = a[:, gx]
    rows = [y for y in range(H) if 150 < col[y][0] < 245 and np.ptp(col[y]) < 6]
    lines = []
    for y in rows:
        if lines and y - lines[-1][-1] <= 1:
            lines[-1].append(y)
        else:
            lines.append([y])
    ys = np.array(sorted((np.mean(l) for l in lines), reverse=True))  # bottom first
    vals = np.arange(len(ys)) * step
    k, c = np.polyfit(ys, vals, 1)
    resid = np.max(np.abs(k * ys + c - vals))
    y0 = int(round(ys[0])) - 2  # scan row just above the zero line
    runs, prev = [], None
    for x in range(x0, x1):
        p = a[y0, x]
        if bar(p):
            if runs and x - runs[-1]["xs"][-1] == 1 and np.abs(p - prev).sum() < 20:
                runs[-1]["xs"].append(x)
            else:
                runs.append({"xs": [x]})
            prev = p
    runs = [r for r in runs if len(r["xs"]) >= 10]
    print(f"{name}: {len(ys)} gridlines (rows {ys[0]:.1f}..{ys[-1]:.1f}), top value {vals[-1]:.1f}, "
          f"max fit residual {resid:.4f}, {abs(1 / k) * 0.01:.2f} px per 0.01, {len(runs)} bars")
    for i, r in enumerate(runs):
        xc = r["xs"][len(r["xs"]) // 2]
        top = y0  # walk up the contiguous bar run (ignores the bluish panel title)
        while top > 0 and bar(a[top - 1, xc]):
            top -= 1
        v = k * (top - 0.5) + c
        res[(name, i)] = v
        print(f"  {MONTHS[i // 5]} {LABELS[i % 5]:4s} x={r['xs'][0]}-{r['xs'][-1]} top_row={top} value={v:.3f}")

print("\nR_raw -> R from the figure:")
for m in range(3):
    cr, ca = res[("CC", 5 * m + 1)], res[("CC", 5 * m + 2)]
    rr, ra = res[("RRSE", 5 * m + 1)], res[("RRSE", 5 * m + 2)]
    print(f"  {MONTHS[m]}: CC {cr:.3f}->{ca:.3f} rel {100*(ca-cr)/cr:5.2f}%  pts {100*(ca-cr):5.2f}  "
          f"rel_new {100*(ca-cr)/ca:5.2f}% | RRSE {rr:.3f}->{ra:.3f} rel {100*(rr-ra)/rr:5.2f}%")
