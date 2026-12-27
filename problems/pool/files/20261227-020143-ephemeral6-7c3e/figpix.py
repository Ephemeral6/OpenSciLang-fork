"""Pixel reading of Fig. 3 (PDF page 5326) of Cochran et al. (2026).

Usage: python -I figpix.py bg-23-5313-2026.pdf
Renders the left part of the figure at 300 dpi (crop kept local, not
redistributed), calibrates the y axis from the tick marks (0.0 ... 1.0) and
prints, for selected box columns, the T/ET of every dark horizontal segment
(whisker caps, box edges, median). Result type: figure reading.
"""
import sys, warnings
warnings.filterwarnings("ignore")
import fitz

doc = fitz.open(sys.argv[1])
page = doc[13]                       # printed page 5326
r = page.rect
clip = fitz.Rect(r.width * 0.08, r.height * 0.08, r.width * 0.62, r.height * 0.37)
pix = page.get_pixmap(dpi=300, clip=clip)
W, H, n = pix.width, pix.height, pix.n
S = pix.samples

def dark(x, y):
    i = (y * W + x) * n
    return S[i] + S[i + 1] + S[i + 2] < 250

def runs(vals):
    g = []
    for v in vals:
        if g and v - g[-1][-1] <= 1:
            g[-1].append(v)
        else:
            g.append([v])
    return [sum(a) / len(a) for a in g]

axis_x = next(x for x in range(40, 200) if sum(dark(x, y) for y in range(H)) > 0.7 * H)
ticks = runs([y for y in range(H) if dark(axis_x - 4, y)])
y1, y0 = ticks[0], ticks[-1]          # 1.0 at top, 0.0 at bottom
val = lambda y: (y0 - y) / (y0 - y1)
print(f"axis x={axis_x}, {len(ticks)} ticks, 1 px = {1/(y0-y1):.4f} T/ET")

# x columns chosen by eye inside each box but off the whisker axis (a vertical
# whisker line would merge the runs); whisker caps are wider than that offset
COLS = [("PP18 CRO (green)", 586), ("PP18 CRO (green)", 598),
        ("LI19 DBF (light blue)", 742), ("LI19 DBF (light blue)", 754),
        ("LI19 CRO (control)", 562), ("SB17 SAV (control)", 303)]
for name, x in COLS:
    ys = runs([y for y in range(int(y1) + 3, int(y0) - 3) if dark(x, y)])
    print(f"{name:24s} x={x}: " + ", ".join(f"{val(y):.3f}" for y in ys))

def box2(a, b):
    """matplotlib/seaborn box for two points (linear quantiles)."""
    return [round(v, 4) for v in (b, a + .75 * (b - a), (a + b) / 2, a + .25 * (b - a), a)]

print("expected 2-point box (max,Q3,median,Q1,min):")
for pair in [(0.46, 0.85), (0.46, 0.86), (0.36, 0.80), (0.36, 0.86)]:
    print("  ", pair, box2(*pair))
print("expected LI19 CRO {0.44,0.59,0.62}: max .62 Q3 .605 med .59 Q1 .515 min .44")
