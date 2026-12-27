"""Digitise dashed trend lines in Fig. 7 of Gutierrez-Guerra et al. (2024).
Usage:
  python -I fig7_trend.py FIG7.png            # embedded bitmap extracted from the PDF (2067x951 px)
  python -I fig7_trend.py --control           # synthetic positive / negative controls (needs matplotlib)
Needs numpy and Pillow. Gridline values were read by eye from the tick labels.
"""
import sys, warnings, numpy as np
warnings.simplefilter("ignore", np.exceptions.RankWarning) if hasattr(np, "exceptions") else None
from PIL import Image

ORANGE = lambda r, g, b: (r > 225) & (g > 125) & (g < 190) & (b > 90) & (b < 160) & (r - b > 80)
BLUE = lambda r, g, b: (b > 140) & (b < 205) & (r > 90) & (r < 165) & (b - r > 25) & (abs(g - r) < 30)

def gridlines(gray, x0, x1, y0, y1, frac=0.25):
    sub = gray[y0:y1, x0:x1]
    def group(idx):
        out, cur = [], []
        for i in idx:
            if cur and i != cur[-1] + 1:
                out.append(float(np.mean(cur))); cur = []
            cur.append(i)
        if cur: out.append(float(np.mean(cur)))
        return out
    rows = group([y0 + i for i, v in enumerate(sub.sum(1)) if v > frac * (x1 - x0)])
    cols = group([x0 + j for j, v in enumerate(sub.sum(0)) if v > frac * (y1 - y0)])
    return rows, cols

def ransac(xs, ys, iters=4000, tol=2.0, minsep=300, seed=1):
    rng = np.random.default_rng(seed)
    best, bestn = None, -1
    n = len(xs)
    for _ in range(iters):
        i, j = rng.integers(0, n, 2)
        if abs(xs[i] - xs[j]) < minsep: continue
        m = (ys[j] - ys[i]) / (xs[j] - xs[i]); c = ys[i] - m * xs[i]
        inl = np.abs(ys - (m * xs + c)) < tol
        k = int(inl.sum())
        if k > bestn: bestn, best = k, inl
    m, c = np.polyfit(xs[best], ys[best], 1)
    return m, c, bestn, float(np.ptp(xs[best]))

def slope_per_decade(arr, box, ycal, xcal, colour, exclude=None):
    """box=(x0,x1,y0,y1) plot area; ycal=[(px,value),...]; xcal=[(px,year),...]"""
    r, g, b = arr[..., 0], arr[..., 1], arr[..., 2]
    mask = colour(r, g, b)
    x0, x1, y0, y1 = box
    yy, xx = np.nonzero(mask[y0:y1, x0:x1]); xx = xx + x0; yy = yy + y0
    if exclude:
        ex0, ex1, ey0, ey1 = exclude
        keep = ~((xx >= ex0) & (xx <= ex1) & (yy >= ey0) & (yy <= ey1)); xx, yy = xx[keep], yy[keep]
    m, c, n, span = ransac(xx.astype(float), yy.astype(float))
    pv = np.polyfit([p for p, _ in ycal], [v for _, v in ycal], 1)[0]   # value per px (negative)
    py = np.polyfit([p for p, _ in xcal], [v for _, v in xcal], 1)[0]   # year per px
    return m * pv / py * 10.0, n, span

def run_figure(path):
    arr = np.array(Image.open(path).convert("RGB")).astype(int)
    r, g, b = arr[..., 0], arr[..., 1], arr[..., 2]
    gray = (abs(r - g) < 6) & (abs(g - b) < 6) & (r > 150) & (r < 225)
    H, W = gray.shape
    print("image", W, "x", H)
    # panel boxes (plot interiors, chosen by eye on the bitmap), y-label values read by eye
    panels = {
        # (approximate pixel row read by eye next to each tick label, value); snapped to the detected gridline
        "a CalUS": ((90, 1000, 60, 440), [(80, 10), (187, 8), (291, 6), (396, 4)]),
        "b CanUS": ((1165, 2060, 60, 440), [(182, 10), (321, 8)]),
        "c HuUS": ((90, 1000, 515, 940), [(630, 12), (752, 10), (871, 8)]),
        "d BeUS": ((1165, 2060, 515, 940), [(655, 10), (802, 8)]),
    }
    table3 = {"a CalUS": (0.24, 0.37), "b CanUS": (0.04, 0.17), "c HuUS": (0.33, 0.54), "d BeUS": (0.015, -0.02)}
    out = {}
    for name, (box, labels) in panels.items():
        x0, x1, y0, y1 = box
        rows, cols = gridlines(gray, x0 - 5, x1, y0, y1)
        rows10, _ = gridlines(gray, x0 - 5, x1, y0, y1, frac=0.10)
        # x gridlines are 5-year spaced; years assigned from the first visible line = 1985 (left panels: 1980 axis line excluded by box)
        cols = [x for x in cols if x0 < x < x1]
        step = np.median(np.diff(cols))
        xcal = [(x, 1985 + 5 * round((x - cols[0]) / step)) for x in cols]
        ycal = []
        for guess, val in labels:
            near = min(rows10, key=lambda y: abs(y - guess))
            assert abs(near - guess) <= 6, (name, guess, rows10)
            ycal.append((near, val))
        excl = (1780, 2060, 515, 720) if name.startswith("d") else None   # legend box in panel d
        so, no, spo = slope_per_decade(arr, box, ycal, xcal, ORANGE, excl)
        sb, nb, spb = slope_per_decade(arr, box, ycal, xcal, BLUE, excl)
        px_per_unit = abs(1 / np.polyfit([p for p, _ in ycal], [v for _, v in ycal], 1)[0])
        px_per_dec = 10 / np.polyfit([p for p, _ in xcal], [v for _, v in xcal], 1)[0]
        e, n_ = table3[name]
        print(f"{name}: ycal={[(round(p,1),v) for p,v in ycal]}  {px_per_unit:.1f} px/mbar, {px_per_dec:.1f} px/decade")
        print(f"   ERA5 measured {so:+.3f} (inliers {no}, x-span {spo:.0f}px)  Table3 {e:+.3f}  diff {so-e:+.3f}")
        print(f"   NCEP measured {sb:+.3f} (inliers {nb}, x-span {spb:.0f}px)  Table3 {n_:+.3f}  diff {sb-n_:+.3f}")
        out[name] = (so, sb)
    return out

def control():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt, tempfile, os
    rng = np.random.default_rng(7)
    t = np.arange(1982, 2024, 1 / 12)
    # known trends (mbar/decade): panel -> (ERA5, NCEP)
    truth = {"a CalUS": (0.24, 0.37), "b CanUS": (0.04, 0.17), "c HuUS": (0.33, 0.54), "d BeUS": (0.15, -0.02)}
    base = {"a CalUS": (5.8, 5.9), "b CanUS": (9.7, 9.1), "c HuUS": (9.7, 9.3), "d BeUS": (8.3, 9.3)}
    ylim = {"a CalUS": (3, 10.5), "b CanUS": (6.2, 11.8), "c HuUS": (7.3, 13.8), "d BeUS": (6.6, 11.8)}
    def make(tr, fname):
        fig, axs = plt.subplots(2, 2, figsize=(2067 / 300, 951 / 300), dpi=300)
        for ax, name in zip(axs.flat, truth):
            for k, col in ((0, "#f8a07c"), (1, "#7886ae")):
                trend = base[name][k] + tr[name][k] * (t - 1982) / 10
                noise = np.convolve(rng.normal(0, 1.2, t.size), np.ones(12) / 12, "same") * 1.5
                ax.plot(t, trend + noise, color=col, lw=0.8)
                ax.plot(t, trend, color=col, lw=1.0, ls="--")
            ax.set_xlim(1980, 2026); ax.set_ylim(*ylim[name]); ax.grid(True, color="#cccccc", lw=0.6)
            ax.tick_params(labelsize=4)
        fig.subplots_adjust(left=0.04, right=0.99, bottom=0.06, top=0.95, wspace=0.12, hspace=0.25)
        fig.savefig(fname, dpi=300); plt.close(fig)
    d = tempfile.mkdtemp()
    for label, tr in (("positive (true BeUS ERA5 = 0.15)", truth),
                      ("negative (BeUS ERA5 injected = 0.015)", {**truth, "d BeUS": (0.015, -0.02)})):
        f = os.path.join(d, "synthetic.png"); make(tr, f)
        arr = np.array(Image.open(f).convert("RGB")).astype(int)
        r, g, b = arr[..., 0], arr[..., 1], arr[..., 2]
        gray = (abs(r - g) < 6) & (abs(g - b) < 6) & (r > 150) & (r < 225)
        H, W = gray.shape
        print("CONTROL", label, "image", W, "x", H)
        axs_boxes = {}
        # locate the four axes from matplotlib's own geometry
        fig, axs = plt.subplots(2, 2, figsize=(2067 / 300, 951 / 300), dpi=300)
        fig.subplots_adjust(left=0.04, right=0.99, bottom=0.06, top=0.95, wspace=0.12, hspace=0.25)
        for ax, name in zip(axs.flat, truth):
            ax.set_xlim(1980, 2026); ax.set_ylim(*ylim[name])
            bb = ax.get_window_extent()
            x0, x1 = int(bb.x0) + 4, int(bb.x1) - 4; y0, y1 = H - int(bb.y1) + 4, H - int(bb.y0) - 4
            # exact calibration from the axes transform
            to_px = lambda xv, yv: ax.transData.transform((xv, yv))
            ycal = [(H - to_px(1990, v)[1], v) for v in ylim[name]]
            xcal = [(to_px(yr, 8)[0], yr) for yr in (1985, 2020)]
            so, _, _ = slope_per_decade(arr, (x0, x1, y0, y1), ycal, xcal, ORANGE)
            sb, _, _ = slope_per_decade(arr, (x0, x1, y0, y1), ycal, xcal, BLUE)
            print(f"   {name}: ERA5 true {tr[name][0]:+.3f} measured {so:+.3f} err {so-tr[name][0]:+.4f} | NCEP true {tr[name][1]:+.3f} measured {sb:+.3f} err {sb-tr[name][1]:+.4f}")
        plt.close(fig)

if __name__ == "__main__":
    if sys.argv[1:] == ["--control"]:
        control()
    else:
        run_figure(sys.argv[1])
