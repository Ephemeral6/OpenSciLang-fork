"""Independent check of Watson & Lim (2026), GeoHazards 7(2):51.

1. Sign test with the text values only: Sec. 3.1 (Jeju relative 5.6 = highest,
   Incheon geocentric 5.7 = highest) and Table 3 ALT-TG VLM.
2. Digitise the 2025 (black) bars of Figure 3 (g003.png, 2380x3776 px) and
   test geo = rel + VLM against geo = rel - VLM for all seven stations.
3. Table 2 GIA de-correction / percent change; Table 3 significance at 1.96 sigma.
Figure 3 image (CC BY 4.0, MDPI):
https://mdpi-res.com/geohazards/geohazards-07-00051/article_deploy/html/images/geohazards-07-00051-g003.png
Requires numpy and Pillow. Usage: python fig3_check.py g003.png
"""
import sys
from fractions import Fraction as F
import numpy as np
from PIL import Image

ST = ["Incheon", "Mokpo", "Jeju", "Yeosu", "Busan", "Ulsan", "Mukho"]
VLM_T3 = dict(Incheon=(1.82, .59), Mokpo=(-1.39, .52), Jeju=(-1.56, .45),
              Yeosu=(2.17, .44), Busan=(0.27, .33), Ulsan=(0.1, .39), Mukho=(0.68, .52))

print("== 1. text-only sign test ==")
rel_jeju, geo_inch = 5.6, 5.7
for s, name in ((+1, "geo = rel + VLM"), (-1, "geo = rel - VLM")):
    rel_inch = geo_inch - s * VLM_T3["Incheon"][0]
    geo_jeju = rel_jeju + s * VLM_T3["Jeju"][0]
    ok = rel_inch < rel_jeju and geo_jeju < geo_inch
    print(f"{name}: implied Incheon rel = {rel_inch:.2f}, Jeju geo = {geo_jeju:.2f}; "
          f"consistent with 'Jeju highest rel' and 'Incheon highest geo': {ok}")

print("== 2. Figure 3 digitisation ==")
im = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
H, W, _ = im.shape
R, G, B = im[..., 0], im[..., 1], im[..., 2]
dark = (G < 70) & (B < 70) & (R < 170)     # black, or black under the red band
# plot frame x-range and 2025-box x-ranges, read off the image (display px * 1.887)
sc = W / 1261.0
x0, x1 = int(130 * sc), int(1240 * sc)
boxes = [(212, 272), (375, 432), (535, 592), (693, 750), (852, 910), (1012, 1070), (1170, 1228)]
panels = {"rel": (15, 628), "vlm": (640, 1253), "geo": (1265, 1888)}   # display y-ranges

def runs(mask):
    out, start = [], None
    for i, v in enumerate(list(mask) + [False]):
        if v and start is None:
            start = i
        elif not v and start is not None:
            out.append((start, i - 1)); start = None
    return out

res = {}
for p, (ya, yb) in panels.items():
    ya, yb = int(ya * sc), int(yb * sc)
    # dashed gridlines: rows where 25-75 % of the plot width is dark
    frac = dark[ya:yb, x0:x1].mean(axis=1)
    grid = [ya + (a + b) / 2 for a, b in runs((frac > 0.25) & (frac < 0.75)) if b - a < 6]
    # gridlines are 2 mm/yr apart; keep the regular ladder
    grid = np.array(grid)
    d = np.median(np.diff(grid))
    vals = 10 - 2 * np.round((grid - grid[0]) / d)
    # robust: fit, snap each detected row to the nearest even value, drop rows >0.2 off, refit
    k, c = np.polyfit(grid, vals, 1)
    for _ in range(3):
        vals = 2 * np.round((k * grid + c) / 2)
        keep = np.abs(k * grid + c - vals) < 0.2
        k, c = np.polyfit(grid[keep], vals[keep], 1)
    resid = np.abs(k * grid[keep] + c - vals[keep]).max()
    print(p, "gridline values kept:", vals[keep].astype(int).tolist(), "dropped rows:", grid[~keep].tolist())
    res[p] = {}
    for st, (bl, br) in zip(ST, boxes):
        xa, xb = int((bl + 8) * sc), int((br - 8) * sc)
        full = dark[ya:yb, xa:xb].mean(axis=1) > 0.9
        thick = [(a, b) for a, b in runs(full) if b - a >= 7]
        if len(thick) != 1:
            res[p][st] = float("nan"); continue
        a, b = thick[0]
        res[p][st] = k * (ya + (a + b) / 2) + c
    print(f"{p}: {keep.sum()} gridlines, {k*1000:.3f} mm/yr per 1000 px, max grid residual {resid:.3f}")

print(f"{'station':8s} {'rel':>6s} {'VLM':>6s} {'T3':>6s} {'geo':>6s} {'rel+VLM':>8s} {'rel-VLM':>8s}")
dp, dm = [], []
for st in ST:
    r, v, g = res["rel"][st], res["vlm"][st], res["geo"][st]
    dp.append(g - (r + v)); dm.append(g - (r - v))
    print(f"{st:8s} {r:6.2f} {v:6.2f} {VLM_T3[st][0]:6.2f} {g:6.2f} {r+v:8.2f} {r-v:8.2f}")
print(f"max |geo-(rel+VLM)| = {np.nanmax(np.abs(dp)):.2f}; max |geo-(rel-VLM)| = {np.nanmax(np.abs(dm)):.2f}")
print("rank by rel:", sorted(ST, key=lambda s: -res['rel'][s]))
print("rank by geo:", sorted(ST, key=lambda s: -res['geo'][s]))

print("== 3a. Table 2 (exact fractions) ==")
T2 = [("whole", "3.55", "3.08", "0.50", "3.58", "0.85"), ("A", "3.68", "3.23", "0.54", "3.77", "2.45"),
      ("B", "3.41", "3.01", "0.50", "3.51", "2.93"), ("C", "4.15", "4.09", "0.51", "4.60", "10.84"),
      ("D", "3.30", "2.77", "0.47", "3.24", "-1.82")]
for a, y19, y24, gia, adj, ch in T2:
    s = F(y24) + F(gia)
    pct = (s - F(y19)) / F(y19) * 100
    print(f"{a:5s} 2024+GIA = {float(s):.2f} (table {adj}); change = {float(pct):.4f}% (table {ch})")

print("== 3b. Table 3 ALT-TG significance, |VLM| > 1.96 sigma ==")
for st in ST:
    v, s = VLM_T3[st]
    lo, hi = v - 1.96 * s, v + 1.96 * s
    tag = "uplift" if lo > 0 else ("subsidence" if hi < 0 else "no trend")
    print(f"{st:8s} {v:+.2f} [{lo:+.2f}, {hi:+.2f}] -> {tag}")
