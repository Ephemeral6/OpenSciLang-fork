"""Digitize Figure 8 of Water 2024, 16, 3492 from the embedded bitmap.
Usage: python -I digitize.py fig8.png        (bitmap extracted from PDF xref 297)
       python -I digitize.py --synthetic     (positive control with a known curve)
"""
import sys
import numpy as np
from PIL import Image, ImageDraw

def load(path):
    return np.asarray(Image.open(path).convert('RGB')).astype(int)

def gridlines(img):
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    gray = (abs(r - g) < 8) & (abs(g - b) < 8) & (r > 190) & (r < 235)
    rows = np.where(gray.sum(1) > 0.5 * img.shape[1])[0]
    cols = np.where(gray.sum(0) > 0.5 * img.shape[0])[0]
    def group(ix):
        out, cur = [], [ix[0]]
        for i in ix[1:]:
            if i - cur[-1] <= 2: cur.append(i)
            else: out.append(np.mean(cur)); cur = [i]
        out.append(np.mean(cur)); return out
    return group(rows), group(cols)

def mask(img, which):
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    if which == 'orange':   # ~ (237,125,49)
        return (r > 200) & (g > 80) & (g < 170) & (b < 110)
    if which == 'blue':     # ~ (68,114,196)
        return (b > 150) & (r < 120) & (g > 80) & (g < 160)

def calib(rows, cols):
    # 6 horizontal lines = 10,8,6,4,2,0 bar (top -> bottom); 6 vertical = 0..5 s
    rows = sorted(rows); cols = sorted(cols)
    assert len(rows) == 6 and len(cols) == 6, (rows, cols)
    py = np.polyfit(rows, [10, 8, 6, 4, 2, 0], 1)
    px = np.polyfit(cols, [0, 1, 2, 3, 4, 5], 1)
    return py, px

def extract(img, which, py, px):
    m = mask(img, which)
    ys, xs = np.nonzero(m)
    p = np.polyval(py, ys); t = np.polyval(px, xs)
    return t, p

def report(img, label):
    rows, cols = gridlines(img)
    py, px = calib(rows, cols)
    print(f"[{label}] grid rows {np.round(rows,1)} cols {np.round(cols,1)}")
    print(f"[{label}] bar per pixel {abs(py[0]):.4f}, s per pixel {px[0]:.5f}")
    out = {}
    for which in ('orange', 'blue'):
        t, p = extract(img, which, py, px)
        if t.size == 0: continue
        sel = (t >= 0) & (t <= 5) & (p > -0.3) & (p < 10.3)   # plot area only
        t, p = t[sel], p[sel]
        late = (t > 3.0) & (t < 4.9)
        early = t < 0.3
        res = dict(n=t.size, max=p.max(), t_at_max=t[p.argmax()], min=p.min(), t_at_min=t[p.argmin()],
                   late_median=np.median(p[late]) if late.any() else float('nan'),
                   early_max=p[early].max() if early.any() else float('nan'))
        # half line width from the flat late segment (pixels per column), converted to bar
        if late.any():
            ys = np.round((p[late] - py[1]) / py[0]).astype(int)
            xs = np.round((t[late] - px[1]) / px[0]).astype(int)
            per_col = np.bincount(xs - xs.min())
            thick = np.median(per_col[per_col > 0])
            res['line_px'] = float(thick)
            res['half_width_bar'] = float(thick / 2 * abs(py[0]))
        out[which] = res
        print(f"[{label}] {which}: " + ", ".join(f"{k}={v:.3f}" if isinstance(v, float) else f"{k}={v}" for k, v in res.items()))
    hw = out.get('blue', {}).get('half_width_bar', out.get('orange', {}).get('half_width_bar'))
    for which, res in out.items():
        print(f"[{label}] {which}: centre-line max={res['max']-hw:.3f}, min={res['min']+hw:.3f} (half width {hw:.3f} bar)")
    return out

def synthetic(base):
    """Same canvas/grid as the real figure; draw a known orange curve."""
    rows, cols = gridlines(base)
    py, px = calib(rows, cols)
    im = Image.new('RGB', (base.shape[1], base.shape[0]), 'white')
    d = ImageDraw.Draw(im)
    for r in rows: d.line([(cols[0], r), (cols[-1], r)], fill=(217, 217, 217), width=2)
    for c in cols: d.line([(c, rows[0]), (c, rows[-1])], fill=(217, 217, 217), width=2)
    t = np.linspace(0, 5, 20000)
    p = 5 + 2.2 * np.exp(-t / 0.4) * np.sin(2 * np.pi * t / 0.073 + 1.2)   # known peak/trough
    pts = [((ti - px[1]) / px[0], (pi - py[1]) / py[0]) for ti, pi in zip(t, p)]
    d.line(pts, fill=(237, 125, 49), width=4)
    true = dict(max=p.max(), min=p.min())
    return np.asarray(im).astype(int), true

if __name__ == '__main__':
    if sys.argv[1] == '--synthetic':
        base = load(sys.argv[2])
        img, true = synthetic(base)
        print("synthetic truth:", {k: round(v, 4) for k, v in true.items()})
        report(img, 'synthetic')
    else:
        report(load(sys.argv[1]), 'figure8')
