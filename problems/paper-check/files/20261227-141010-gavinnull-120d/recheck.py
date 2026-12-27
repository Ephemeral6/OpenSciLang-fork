# Independent re-check of Liu et al., "Enhancing Wind Turbine Power Forecast via Convolutional
# Neural Network", Electronics 2021, 10, 261 (doi:10.3390/electronics10030261), publisher PDF.
# Usage: python recheck.py paper.pdf      (needs pymupdf, numpy)
import sys, math
from decimal import Decimal as D, ROUND_HALF_UP
import numpy as np, pymupdf

doc = pymupdf.open(sys.argv[1])
print("pages:", doc.page_count)

print("\n== 1. Sec 3.2 gray values: round(2.18*x) ==")
x = ["8.75", "7.62", "0.31", "0.17", "7.26"]
prod = [D("2.18") * D(v) for v in x]
print("2.18*x    :", [str(p) for p in prod])
print("round     :", [int(p.quantize(D(1), ROUND_HALF_UP)) for p in prod])
print("floor     :", [math.floor(p) for p in prod])
print("2.18*116.57 =", D("2.18") * D("116.57"), "; 255/116.57 = %.4f" % (255 / 116.57))
# glyph positions of the printed series on page 5 (is there a gap between '1' and '0'?)
for b in doc[4].get_text("rawdict")["blocks"]:
    for l in b.get("lines", []):
        for s in l["spans"]:
            t = "".join(c["c"] for c in s["chars"])
            i = t.find("[19 17")
            if i >= 0:
                print("printed   :", repr(t))
                print("glyph x0/x1:", [(c["c"], round(c["bbox"][0], 2), round(c["bbox"][2], 2)) for c in s["chars"][i:i + 13]])

print("\n== 2. Table 3 arithmetic ==")
T = {"MAE": (D("0.09551"), D("0.12097"), 0.00012, 0.00064), "MSE": (D("0.01877"), D("0.04356"), 0.00001, 0.00024)}
for k, (w, n, _, _) in T.items():
    print("%s: no-ripple minus ripple = %s ; relative = %.2f%%" % (k, n - w, 100 * float((n - w) / n)))
print("negative control: 0.12097-0.09551 == 0.02564 ?", T["MAE"][1] - T["MAE"][0] == D("0.02564"))

print("\n== 3. Sec 4.1 / Table 1 counts ==")
days = sum(366 if y % 4 == 0 else 365 for y in (2012, 2013, 2014))
print("days", days, "hours", 24 * days, "| 7:3 of 20000 ->", 20000 * 7 // 10, 20000 * 3 // 10)

def raster(page, k):
    pix = pymupdf.Pixmap(doc, page.get_images(full=True)[k][0])
    if pix.n - pix.alpha > 3: pix = pymupdf.Pixmap(pymupdf.csRGB, pix)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3].astype(int)

print("\n== 4. Figure 8 digitization (page 10 rasters) vs Table 3 ==")
CAL = {"MAE": [(91.5, 0.16), (164.5, 0.14), (238, 0.12), (311, 0.10)],          # gridline rows (px), axis values
       "MSE": [(82.5, 0.07), (172, 0.06), (261, 0.05), (350.5, 0.04), (530, 0.02)]}
RATES = {"MAE": [12.04, 8.33, 28.38, 31.16, 22.47, 27.40, 16.54, 0.21, 16.75, 29.09],  # labels read from Fig. 8
         "MSE": [50.29, 46.27, 63.94, 66.67, 59.38, 61.93, 56.16, 4.37, 51.76, 63.86]}
def bars(mask, y0, y1):
    cols = np.where(mask[y0:y1].sum(0) > 20)[0]
    groups, cur = [], [cols[0]]
    for c in cols[1:]:
        if c == cur[-1] + 1: cur.append(c)
        else: groups.append(cur); cur = [c]
    groups.append(cur)
    return [(np.where(mask[y0:y1, g[2]:g[-2]].mean(1) > 0.5)[0] + y0).min() for g in groups if len(g) >= 10]
for k, label in [(0, "MAE"), (1, "MSE")]:
    a = raster(doc[9], k); r, g, b = a[..., 0], a[..., 1], a[..., 2]
    blue = (b > r + 60) & (b > 120) & (g > 80)
    orange = (r > 200) & (g > 110) & (g < 190) & (b < 110)
    tb, to = bars(blue, 80, a.shape[0] - 40), bars(orange, 80, a.shape[0] - 40)
    cal = np.array(CAL[label]); p = np.polyfit(cal[:, 0], cal[:, 1], 1)
    hb = np.polyval(p, np.array(tb) - 0.5); ho = np.polyval(p, np.array(to) - 0.5)
    rates = np.array(RATES[label])
    print("--", label, "bars", len(tb), len(to), "| zero-value row %.1f" % (-p[1] / p[0]))
    print("with   :", np.round(hb, 4).tolist()); print("without:", np.round(ho, 4).tolist())
    print("rate from bars minus label (pp):", np.round(100 * (1 - hb / ho) - rates, 2).tolist())
    for nm, v in [("with", hb), ("without", ho), ("without=with/(1-label)", hb / (1 - rates / 100))]:
        print("%-24s mean %.5f  var_pop %.6f  var_samp %.6f" % (nm, v.mean(), v.var(), v.var(ddof=1)))
    t = T[label]; print("Table 3: with mean %s var %s | without mean %s var %s" % (t[0], t[2], t[1], t[3]))

print("\n== 5. Figure 1b block grays (page 5, second raster) ==")
g1 = raster(doc[4], 1).mean(2)
x0, x1, y0, y1 = 61, 572, 22, 535        # plot frame (ticks 0 and 99) read from the image
sx, sy = (x1 - x0) / 100, (y1 - y0) / 100
vals = []
for h in [12, 36, 60, 84, 98]:
    top, left = g1[int(y0 + 2 * sy), int(x0 + (h + .5) * sx)], g1[int(y0 + (h + .5) * sy), int(x0 + 2 * sx)]
    vals.append(top); print("hour %2d: top-row gray %.0f, left-column gray %.0f" % (h, top, left))
print("gray/255 :", np.round(np.array(vals) / 255, 3).tolist())
print("g/19     :", np.round(np.array([19, 17, 1, 0, 16]) / 19, 3).tolist())

print("\n== 6. Eq. (2)-(5) as printed: WD = arctan(u/v), WE min-max normalized ==")
def gwf(u, v, d=1.0, quad=False):
    wd = np.arctan2(u, v) if quad else np.arctan(u / v)
    we = 0.5 * d * np.sqrt(u**2 + v**2) ** 3
    wn = (we - we.min()) / (we.max() - we.min())
    xx, yy = wn * np.cos(wd), wn * np.sin(wd)
    return np.outer(xx, xx) + np.outer(yy, yy)
rng = np.random.default_rng(1)
u, v = rng.normal(0, 5, 48), rng.normal(0, 5, 48)
u1, v1 = u.copy(), v.copy(); u1[7] *= -1; v1[7] *= -1
print("arctan: reverse all winds, max|dG| =", np.abs(gwf(-u, -v) - gwf(u, v)).max())
print("arctan: reverse one wind,  max|dG| =", np.abs(gwf(u1, v1) - gwf(u, v)).max())
print("atan2 (control): reverse one wind, max|dG| = %.3g" % np.abs(gwf(u1, v1, quad=True) - gwf(u, v, quad=True)).max())
print("d=1.0 vs d=1.225: max|dG| = %.3g" % np.abs(gwf(u, v, 1.225) - gwf(u, v)).max())
