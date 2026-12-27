"""Independent digitisation of Fig. 1(i) (SS-PFM phase loop) of
Qiao et al., Micromachines 2024, 15, 1352 (published PDF, page 3, embedded 1520x1163 JPEG).
Usage: python -I digit.py p3_img0.jpeg [--selftest]
Axis calibration is detected from tick marks; red square markers are found by
morphological erosion; switching bounds use a -70 deg threshold (midway between plateaus)."""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as ndi


def load(path):
    return np.asarray(Image.open(path).convert("RGB")).astype(int)


def calib(im):
    R, G, B = im[..., 0], im[..., 1], im[..., 2]
    nonwhite = (R + G + B) < 600
    band = nonwhite[1049:1053, 990:1330].sum(0)
    cols = [990 + i for i, v in enumerate(band) if v >= 3]
    groups = np.split(np.array(cols), np.where(np.diff(cols) > 1)[0] + 1)
    # tick marks are 2-3 px wide; wider groups are blue data markers touching the axis
    xt = [g.mean() for g in groups if len(g) <= 3]
    red = (R > 170) & (G < 110) & (B < 110)
    side = red[790:1060, 1338:1342].sum(1)
    rows = [790 + i for i, v in enumerate(side) if v >= 3]
    groups = np.split(np.array(rows), np.where(np.diff(rows) > 1)[0] + 1)
    yt = [g.mean() for g in groups]
    return xt, yt


def markers(im, k=5):
    R, G, B = im[..., 0], im[..., 1], im[..., 2]
    red = (R > 170) & (G < 110) & (B < 110)
    red[:, 1336:] = False; red[:, :1000] = False
    red[:790] = False; red[1050:] = False
    core = ndi.binary_erosion(red, structure=np.ones((k, k)))
    lab, n = ndi.label(core)
    out = []
    for sl in ndi.find_objects(lab):
        ys, xs = sl
        w = xs.stop - xs.start
        yc = (ys.start + ys.stop - 1) / 2
        out.append((xs.start, xs.stop - 1, yc, w))
    return out


def synth(im, vcp, vcn, ax, bx, ay, by):
    """Erase the red trace in the plot box and draw an ideal square loop with the given
    coercive voltages, 6x6 px markers, 0.8 V steps, branches interleaved 0.4 V, 2-px lines.
    Rising branch: -155 / +5 deg; falling branch: +25 / -140 deg."""
    im = im.copy()
    R, G, B = im[..., 0], im[..., 1], im[..., 2]
    red = (R > 150) & (G < 140) & (B < 140)
    red[:, 1336:] = False; red[:, :1000] = False; red[:790] = False; red[1050:] = False
    im[red] = 255
    v2x = lambda v: (v - bx) / ax
    p2y = lambda p: (p - by) / ay
    # rising grid -9.9 + 0.8k, falling grid 9.7 - 0.8k: merged points are evenly 0.4 V apart
    up = np.round(np.arange(-9.9, 9.95, 0.8), 6); dn = np.round(np.arange(9.7, -9.95, -0.8), 6)
    # 0.4 V is only 5.9 px, so markers of the two branches would touch and merge if both sat at
    # the same phase; plateaus are offset by 15-20 deg per branch (13-17 px) to keep them apart
    pts = [(v, -155.0 if v < vcp else 5.0) for v in up] + [(v, 25.0 if v > vcn else -140.0) for v in dn]
    for br in (pts[:len(up)], pts[len(up):]):
        for (va, pa), (vb, pb) in zip(br[:-1], br[1:]):
            for t in np.linspace(0, 1, 200):
                x = v2x(va + t * (vb - va)); y = p2y(pa + t * (pb - pa))
                im[int(round(y)):int(round(y)) + 2, int(round(x)):int(round(x)) + 2] = (255, 0, 0)
    for v, p in pts:
        x, y = int(round(v2x(v))), int(round(p2y(p)))
        im[y - 3:y + 3, x - 3:x + 3] = (255, 0, 0)
    return im, up, dn


def bounds(rows):
    pos_low = max((r for r in rows if r[2] < -70 and 0 < r[1] < 8), key=lambda r: r[1])
    pos_next = min((r for r in rows if r[2] > -70 and r[0] > pos_low[1] + 0.6), key=lambda r: r[0])
    neg_high = min((r for r in rows if r[2] > -70 and r[0] < 0), key=lambda r: r[0])
    neg_next = max((r for r in rows if r[2] < -70 and -8 < r[1] < neg_high[0] - 0.6), key=lambda r: r[1])
    mid = lambda r: (r[0] + r[1]) / 2
    cross = lambda a, b: mid(a) + (mid(b) - mid(a)) * (-70 - a[2]) / (b[2] - a[2])
    return (mid(pos_low), mid(pos_next), cross(pos_low, pos_next),
            mid(neg_high), mid(neg_next), cross(neg_high, neg_next))


def report(tag, rows):
    pl, pn, vcp, nh, nn, vcn = bounds(rows)
    print(f"[{tag}] rising branch: still low phase at {pl:+.2f} V, switched at {pn:+.2f} V, -70 deg crossing {vcp:+.2f} V")
    print(f"[{tag}] falling branch: still high phase at {nh:+.2f} V, switched at {nn:+.2f} V, -70 deg crossing {vcn:+.2f} V")
    return vcp, vcn


def to_rows(im, ax, bx, ay, by):
    return [(ax * x0 + bx, ax * x1 + bx, ay * yc + by, w) for x0, x1, yc, w in sorted(markers(im))]


def main():
    im = load(sys.argv[1])
    xt, yt = calib(im)
    print("x tick centres (px):", [float(v) for v in xt])
    print("y tick centres (px):", [float(v) for v in yt])
    # x: ticks at -10, 0, +10 V  (exclude any stray groups)
    xv = np.array([-10, 0, 10]); xp = np.array(xt)
    ax, bx = np.polyfit(xp, xv, 1)
    yv = np.array([40, 0, -40, -80, -120, -160, -200, -240]); yp = np.array(yt)
    ay, by = np.polyfit(yp, yv, 1)
    print(f"x: {1/ax:.3f} px/V, residual max {np.abs(np.polyval([ax,bx],xp)-xv).max():.3f} V")
    print(f"y: {1/abs(ay):.3f} px/deg, residual max {np.abs(np.polyval([ay,by],yp)-yv).max():.3f} deg")
    ms = markers(im)
    rows = []
    for x0, x1, yc, w in sorted(ms):
        ph = ay * yc + by
        rows.append((ax * x0 + bx, ax * x1 + bx, ph, w))
    print("core blobs: Vleft  Vright  phase  width(px)")
    for r in rows:
        print(f"  {r[0]:7.2f} {r[1]:7.2f} {r[2]:8.1f} {r[3]:4d}")
    report("Fig1(i)", rows)
    if "--selftest" in sys.argv:
        # thresholds chosen off the grids, so each case brackets a distinct pair of samples
        worst = 0.0
        for vcp, vcn in [(3.3, -5.8), (2.0, -2.0), (2.5, -2.5), (4.4, -3.0)]:
            s, up, dn = synth(im, vcp, vcn, ax, bx, ay, by)
            print(f"synthetic loop, true Vc+ = {vcp:+.1f} V, Vc- = {vcn:+.1f} V:")
            rows = to_rows(s, ax, bx, ay, by)
            report("synth", rows)
            pl, pn, _, nh, nn, _ = bounds(rows)
            exp = (up[up < vcp].max(), up[up > vcp].min(), dn[dn > vcn].min(), dn[dn < vcn].max())
            err = [got - e for got, e in zip((pl, pn, nh, nn), exp)]
            worst = max(worst, max(abs(e) for e in err))
            print("  grid values " + " ".join(f"{e:+.2f}" for e in exp)
                  + " V; readout - grid " + " ".join(f"{e:+.3f}" for e in err) + " V")
        print(f"max |readout - grid| over the four bracketing points of all cases: {worst:.3f} V")


if __name__ == "__main__":
    main()
