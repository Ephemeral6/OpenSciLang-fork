"""Independent pixel digitization of Figs 6-8 of Galera-Calero et al., Appl. Sci. 2021, 11, 11270.
Usage: python -I digitize.py DIR
DIR holds applsci-11-11270-g006.png, -g007.png, -g008.png as served by mdpi.com (full-size figures).
Axes are calibrated on the plot frame (Figs 6, 7: frame = axis limits) or on tick marks (Fig 8 x axis).
Series are separated by hue angle because the published colours are washed out by resampling."""
import sys, os
import numpy as np
from PIL import Image
from scipy import ndimage
from scipy.signal import fftconvolve

D = sys.argv[1]
F6 = sys.argv[2] if len(sys.argv) > 2 else 'applsci-11-11270-g006.png'  # optional other copy of Fig 6


def load(n):
    return np.asarray(Image.open(os.path.join(D, n)).convert('RGB')).astype(float)


def frame(a):
    dark = (a.sum(2) < 350)
    rows = np.where(dark.sum(1) > 0.6 * a.shape[1])[0]
    cols = np.where(dark.sum(0) > 0.6 * a.shape[0])[0]
    return rows.min(), rows.max(), cols.min(), cols.max()


def group(v):
    if len(v) == 0:
        return np.array([])
    out, cur = [], [v[0]]
    for x in v[1:]:
        if x - cur[-1] <= 2:
            cur.append(x)
        else:
            out.append(np.mean(cur)); cur = [x]
    out.append(np.mean(cur))
    return np.array(out)


def ticks(a, t, b, l, r):
    dark = (a.sum(2) < 350)
    bx = dark[b - 14:b - 3, l + 4:r - 4].sum(0)
    ly = dark[t + 4:b - 4, l + 4:l + 15].sum(1)
    return group(np.where(bx >= 8)[0] + l + 4), group(np.where(ly >= 8)[0] + t + 4)


def hue_mask(a, windows, min_chroma=18):
    ch = a - a.mean(2, keepdims=True)
    norm = np.linalg.norm(ch, axis=2)
    u = ch[..., 0] - 0.5 * ch[..., 1] - 0.5 * ch[..., 2]
    v = (np.sqrt(3) / 2) * (ch[..., 1] - ch[..., 2])
    ang = np.degrees(np.arctan2(v, u))
    m = np.zeros(norm.shape, bool)
    for lo, hi in windows:
        m |= (ang >= lo) & (ang < hi)
    return m & (norm > min_chroma)


def inside(m, t, b, l, r, legend):
    m = m.copy()
    m[:t + 5, :] = False; m[b - 4:, :] = False; m[:, :l + 5] = False; m[:, r - 4:] = False
    r0, r1, c0, c1 = legend
    m[r0:r1, c0:c1] = False
    return m


BLUE = [(140, 181), (-181, -140)]
ORANGE6 = [(-15, 50)]

# ---------------- Fig 6 ----------------
a = load(F6)
sc = a.shape[1] / 2819  # line thickness and windows scale with image width
t, b, l, r = frame(a)
tx, ty = ticks(a, t, b, l, r)
px = np.polyfit([l, r], [0.0, 3.5], 1); py = np.polyfit([b, t], [-0.8, 1.0], 1)
print(f'Fig6: image {a.shape[1]}x{a.shape[0]} px, frame rows {t}-{b}, cols {l}-{r}; '
      f'{1 / abs(py[0]):.1f} px per heave unit, {1 / px[0]:.1f} px per period')
print('  tick check (frame calibration): x', np.round(np.polyval(px, tx), 3), ' y', np.round(np.polyval(py, ty), 3))
leg = (t, int(t + 0.15 * (b - t)), int(l + 0.7 * (r - l)), r)
blue = inside(hue_mask(a, BLUE), t, b, l, r, leg)
orng = inside(hue_mask(a, ORANGE6), t, b, l, r, leg)
ycen = np.full(a.shape[1], np.nan)
ytopedge = np.full(a.shape[1], np.nan)
for c in range(l, r):
    rr = np.where(blue[:, c])[0]
    if len(rr) == 0:
        continue
    runs = np.split(rr, np.where(np.diff(rr) > max(1, 3 * sc))[0] + 1)
    if len(runs) == 1 and 9 * sc - 1 <= len(rr) <= 16 * sc + 1:  # clean columns: one run of full line thickness
        ycen[c] = rr.mean(); ytopedge[c] = rr.min()
cols = np.where(~np.isnan(ycen))[0]
print(f'  experimental (blue) curve: {len(cols)} clean columns, x {np.polyval(px, cols.min()):.3f}-{np.polyval(px, cols.max()):.3f}')


def extremum(xlo, xhi, mode):
    c0, c1 = int(np.polyval(np.polyfit([0, 3.5], [l, r], 1), xlo)), int(np.polyval(np.polyfit([0, 3.5], [l, r], 1), xhi))
    cc = np.arange(c0, c1); yy = ycen[c0:c1]; ok = ~np.isnan(yy)
    cc, yy = cc[ok], yy[ok]
    k = np.argmin(yy) if mode == 'max' else np.argmax(yy)
    # refine with a parabola through clean columns within +-80 px of the raw extremum
    w = np.abs(cc - cc[k]) <= 80 * sc
    p = np.polyfit(cc[w], yy[w], 2)
    cv = -p[1] / (2 * p[0]); rv = np.polyval(p, cv)
    return cc[k], yy[k], cv, rv, int(w.sum())


res = {}
for lbl, lo, hi, mode in [('peak1', 0.85, 1.25, 'max'), ('peak2', 1.75, 2.2, 'max'), ('peak3', 2.75, 3.08, 'max'),
                          ('trough1', 0.4, 0.75, 'min'), ('trough2', 1.35, 1.7, 'min'), ('trough3', 2.3, 2.7, 'min')]:
    c, rw, cv, rv, nw = extremum(lo, hi, mode)
    res[lbl] = rv
    nl = int((np.abs(np.arange(l, r)[~np.isnan(ycen[l:r])] - cv) <= 80).sum())
    print(f'  {lbl}: highest/lowest clean column {c} centre row {rw:.1f} ({np.polyval(py, rw):+.4f}); parabola x={np.polyval(px, cv):.3f} '
          f'row {rv:.1f} -> {np.polyval(py, rv):+.4f} ({nw} cols)')
    res[lbl + '_raw'] = rw
d0 = res['peak2_raw'] - res['peak3_raw']
print(f'  raw (highest clean column): peak3 higher than peak2 by {d0:.1f} px = {d0 * abs(py[0]):.4f} heave units')
d = res['peak2'] - res['peak3']
print(f'  parabola: last positive peak higher than previous by {d:.1f} px at full size = {d * abs(py[0]):.4f} heave units')
print(f'  figure width at which the parabola difference would be 5 px: {5 / d * a.shape[1]:.0f} px')
for wpx in (1410, 700, 550):
    print(f'    same difference if the figure is {wpx} px wide: {d * wpx / a.shape[1]:.1f} px')
lastc = cols.max()
print(f'  curve ends at x={np.polyval(px, lastc):.3f}, value {np.polyval(py, ycen[lastc]):+.4f} (below peak3, so peak3 is a local maximum)')
dt = res['trough3'] - res['trough2']
print(f'  trough3 vs trough2 (|depth| change): {dt:.1f} px, i.e. trough3 is {"shallower" if dt < 0 else "deeper"}')

if len(sys.argv) > 2:
    sys.exit()
# ---------------- Figs 7, 8 ----------------


def markers(m, radii=range(12, 30), thr=0.3):
    # circle markers: correlate the colour mask with ring kernels, keep strong local maxima
    best = np.zeros(m.shape); bestr = np.zeros(m.shape)
    mf = m.astype(float)
    for R in radii:
        yy, xx = np.mgrid[-R - 3:R + 4, -R - 3:R + 4]
        rad = np.hypot(yy, xx)
        ring = (np.abs(rad - R) <= 2.5).astype(float)
        resp = fftconvolve(mf, ring / ring.sum(), mode='same')
        upd = resp > best
        best[upd] = resp[upd]; bestr[upd] = R
    mx = ndimage.maximum_filter(best, size=45)
    cand = np.argwhere((best == mx) & (best > thr))
    out = []
    for rw, c in sorted(cand.tolist(), key=lambda q: -best[q[0], q[1]]):
        if any(np.hypot(c - o[0], rw - o[1]) < 30 for o in out):
            continue  # same marker (flat maximum)
        R = bestr[rw, c]
        out.append((float(c), float(rw), 2 * R, 2 * R, round(float(best[rw, c]), 2)))
    print('    ring candidates (col,row,diam,score):', [(int(o[0]), int(o[1]), int(o[2]), o[4]) for o in out])
    return [o[:4] for o in out]


def line_fit(m, holes, px, py):
    m = m.copy()
    for c, rw, h, w in holes:
        m[max(0, int(rw - h)):int(rw + h), max(0, int(c - w)):int(c + w)] = False
    rr, cc = np.where(m)
    x = np.polyval(px, cc); y = np.polyval(py, rr)
    s = np.polyfit(x, y, 1)
    for _ in range(3):  # trim stray pixels (>3 sigma) and refit
        res_ = y - np.polyval(s, x); k = np.abs(res_) < 3 * res_.std() + 1e-9
        x, y = x[k], y[k]; s = np.polyfit(x, y, 1)
    return s, len(x), x.min(), x.max()


def lsq(pts):
    x = np.array([p[0] for p in pts]); y = np.array([p[1] for p in pts])
    return np.polyfit(x, y, 1)


specs = [
    ('Fig7', 'applsci-11-11270-g007.png', (0.1, 0.8), (0.0, 0.35),
     {'exp': BLUE, 'comp': [(33, 75)]}, {'exp-fit': [(0, 33)], 'comp-fit': [(-85, -50)]}, 'lower', {'exp': 0.38, 'comp': 0.38}),
    ('Fig8', 'applsci-11-11270-g008.png', None, (0.2, 0.3),
     {'exp': [(-30, 20)], 'comp': [(-135, -95)]}, {'exp-fit': [(-30, 20)], 'comp-fit': [(-135, -95)]}, 'upper', {'exp': 0.6, 'comp': 0.4}),
]
for fig, fname, xlim, ylim, ptsp, linep, legpos, thrs in specs:
    a = load(fname)
    t, b, l, r = frame(a)
    tx, ty = ticks(a, t, b, l, r)
    py = np.polyfit([b, t], list(ylim), 1)
    if xlim is not None:
        px = np.polyfit([l, r], list(xlim), 1)
    else:
        dd = np.diff(tx); step = np.median(dd)
        # drop spurious marks that are off the regular tick grid
        k = np.ones(len(tx), bool)
        for i in range(len(tx)):
            nearest = np.min(np.abs((tx[i] - tx[0]) / step - np.round((tx[i] - tx[0]) / step)))
            k[i] = nearest < 0.05
        tx = tx[k]; step = np.median(np.diff(tx))
        xv = 0.1 + 0.1 * np.round((tx - tx[0]) / step)  # first interior tick is labelled 0.1
        px = np.polyfit(tx, xv, 1)
    print(f'{fig}: image {a.shape[1]}x{a.shape[0]} px, frame rows {t}-{b}, cols {l}-{r}')
    print('  tick check: x', np.round(np.polyval(px, tx), 4), ' y', np.round(np.polyval(py, ty), 4))
    if legpos == 'lower':
        leg = (int(t + 0.65 * (b - t)), b, int(l + 0.62 * (r - l)), r)
    else:
        leg = (t, int(t + 0.25 * (b - t)), int(l + 0.70 * (r - l)), r)
    allpts, holes = {}, []
    for name, win in ptsp.items():
        ms = markers(inside(hue_mask(a, win), t, b, l, r, leg), thr=thrs[name])
        holes += ms
        pts = sorted([(np.polyval(px, c), np.polyval(py, rw)) for c, rw, h, w in ms], key=lambda p: -p[0])
        allpts[name] = pts
        print(f'  {name} markers (mean amplitude, damping factor):', [(round(float(p[0]), 4), round(float(p[1]), 4)) for p in pts])
    for name, pts in allpts.items():
        s = lsq(pts)
        print(f'   LSQ {name}, all {len(pts)} points: slope {s[0]:.4f}, intercept {s[1]:.4f}')
        if fig == 'Fig7' and len(pts) > 3:
            s2 = lsq(pts[:-2])
            print(f'   LSQ {name}, without the two smallest-amplitude points: slope {s2[0]:.4f}, intercept {s2[1]:.4f}')
    for name, win in linep.items():
        s, n, x0, x1 = line_fit(inside(hue_mask(a, win), t, b, l, r, leg), holes, px, py)
        print(f'   drawn line {name}: slope {s[0]:.4f}, intercept {s[1]:.4f} ({n} px, x {x0:.3f}-{x1:.3f})')
