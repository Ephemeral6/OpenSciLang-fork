"""Independent digitization and cross-check of Figures 4-7 in
Yang et al., Micromachines 2023, 14(10), 1844 (doi:10.3390/mi14101844).

Usage:
    python indep_digitize.py <dir_with_g004_to_g007_png>
"""
import os
import sys
import numpy as np
from PIL import Image
from scipy import ndimage

TEMPS = [303, 333, 363, 393, 423, 453, 483]


def find_axes(img, side):
    H, W, _ = img.shape
    x0, x1 = (0, W // 2) if side == "left" else (W // 2, W)
    dark = img[:, x0:x1, :].mean(axis=2) < 60
    h_cand = np.where(dark.sum(axis=1) > 0.45 * (x1 - x0))[0]
    v_cand = np.where(dark.sum(axis=0) > 0.45 * H)[0]
    top_c = h_cand[h_cand - h_cand[0] < 15]
    bot_c = h_cand[h_cand[-1] - h_cand < 15]
    left_c = v_cand[v_cand - v_cand[0] < 15]
    right_c = v_cand[v_cand[-1] - v_cand < 15]
    return (
        float(left_c.mean()) + x0,
        float(right_c.mean()) + x0,
        float(top_c.mean()),
        float(bot_c.mean()),
    )


def find_ticks(img, box):
    xl, xr, yt, yb = (int(round(v)) for v in box)
    dark = img.mean(axis=2) < 80
    bx = dark[yb - 24 : yb - 10, xl + 8 : xr - 8].sum(axis=0)
    cx = np.where(bx > 10)[0]
    x_ticks = [
        float(g.mean() + xl + 8)
        for g in np.split(cx, np.where(np.diff(cx) > 5)[0] + 1)
        if len(g) >= 2
    ]
    by = dark[yt + 8 : yb - 8, xl + 10 : xl + 24].sum(axis=1)
    ry = np.where(by > 10)[0]
    y_ticks = [
        float(g.mean() + yt + 8)
        for g in np.split(ry, np.where(np.diff(ry) > 5)[0] + 1)
        if len(g) >= 2
    ]
    return x_ticks, y_ticks


def fit_linear(px, val):
    coef = np.polyfit(px, val, 1)
    pred = np.polyval(coef, px)
    max_res = float(np.max(np.abs(pred - val)))
    return coef, max_res


def color_masks(sub):
    r, g, b = sub[:, :, 0].astype(int), sub[:, :, 1].astype(int), sub[:, :, 2].astype(int)
    return {
        "black": (r < 60) & (g < 60) & (b < 60),
        "red": (r > 180) & (g < 80) & (b < 80),
        "blue": (b > 180) & (r < 80) & (g < 80),
        "cyan": (r < 60) & (g > 100) & (b > 100),
    }


def extract_points(img, box, cx, cy, legend_rects, erode_size=11):
    xl, xr, yt, yb = (int(round(v)) for v in box)
    pad = 25
    sub = img[yt + pad : yb - pad, xl + pad : xr - pad, :].copy()
    # Mask legend rectangles (given in normalized [x0,y0,x1,y1] inside plot box)
    H, W, _ = sub.shape
    leg_mask = np.zeros((H, W), dtype=bool)
    for lx0, ly0, lx1, ly1 in legend_rects:
        leg_mask[int(ly0 * H) : int(ly1 * H), int(lx0 * W) : int(lx1 * W)] = True

    masks = color_masks(sub)
    struct = np.ones((erode_size, erode_size), dtype=bool)
    res = {}
    for cname, m in masks.items():
        m = m & (~leg_mask)
        er = ndimage.binary_erosion(m, structure=struct)
        lbl, n = ndimage.label(er)
        pts = {}
        for i in range(1, n + 1):
            ys, xs = np.where(lbl == i)
            if len(xs) < 12:
                continue
            px = float(xs.mean()) + xl + pad
            py = float(ys.mean()) + yt + pad
            tx = float(np.polyval(cx, px))
            ty = float(np.polyval(cy, py))
            # Match to nearest nominal temperature within 3 K
            nearest = min(TEMPS, key=lambda t: abs(t - tx))
            if abs(tx - nearest) <= 3.0:
                if nearest not in pts or len(xs) > pts[nearest][3]:
                    pts[nearest] = (round(tx, 2), ty, px, py, len(xs))
        res[cname] = {t: (v[1], v[2], v[3], v[4]) for t, v in pts.items()}
    return res


def main(data_dir):
    specs = [
        ("fig4a", "g004.png", "left", [300, 350, 400, 450, 500], [1000, 800, 600, 400, 200], [(0.45, 0.0, 0.99, 0.42)], 11, True, False),
        ("fig4b", "g004.png", "right", [300, 350, 400, 450, 500], [0, -50, -100, -150, -200], [(0.03, 0.0, 0.85, 0.36)], 11, True, False),
        ("fig5b", "g005.png", "right", [300, 350, 400, 450, 500], [2.0, 1.5, 1.0, 0.5, 0.0], [(0.43, 0.25, 0.99, 0.62)], 11, True, True),
        ("fig6a", "g006.png", "left", [300, 350, 400, 450, 500], [600, 400, 200, 0], [(0.43, 0.0, 0.99, 0.38)], 11, True, True),
        ("fig6b", "g006.png", "right", [300, 350, 400, 450, 500], [0, -50, -100, -150, -200], [(0.35, 0.14, 0.96, 0.52)], 11, True, True),
        ("fig7b", "g007.png", "right", [300, 350, 400, 450, 500], [1.5, 1.2, 0.9, 0.6, 0.3, 0.0], [(0.43, 0.0, 0.99, 0.40)], 11, True, False),
    ]
    data = {}
    slopes = {}
    print("=== CALIBRATION ===")
    for name, fname, side, xvals, yvals, leg, er_sz, x_has_right, y_has_bot_or_top in specs:
        img = np.array(Image.open(os.path.join(data_dir, fname)).convert("RGB"))
        box = find_axes(img, side)
        xt, yt = find_ticks(img, box)
        xl, xr, top, bot = box
        xpx = xt + ([xr] if x_has_right else [])
        if name == "fig5b":
            ypx = yt + [bot]
        elif name == "fig6a":
            ypx = [top] + yt + [bot]
        elif name == "fig6b":
            ypx = yt + [bot]
        elif name == "fig7b":
            ypx = [top] + yt
        else:
            ypx = yt
        cx, rx = fit_linear(xpx, xvals)
        cy, ry = fit_linear(ypx, yvals)
        slopes[name] = abs(cy[0])
        print(f"{name}: box=({xl:.1f},{xr:.1f},{top:.1f},{bot:.1f}) | x_res={rx:.3f} K | y_res={ry:.5f} | dy/px={abs(cy[0]):.6f}")
        pts = extract_points(img, box, cx, cy, leg, erode_size=er_sz)
        data[name] = pts
        for col in ("black", "red"):
            found = sorted(pts[col].items())
            summary = ", ".join(f"{t}K:{v[0]:.4f}" for t, v in found)
            print(f"  {col:5s} ({len(found)}/7): {summary}")

    print("\n=== NOMINAL COMPOSITION PF RATIO: Fig 5b red / Fig 7b black (Mg3.55Bi1.27Sb0.7Te0.03) ===")
    for t in [303, 423, 483]:
        p5 = data["fig5b"]["red"][t][0]
        p7 = data["fig7b"]["black"][t][0]
        ratio = p5 / p7
        print(f"T={t}K: fig5b_red={p5:.4f}, fig7b_black={p7:.4f}, ratio={ratio:.4f}")
        for dpx in (10, 20):
            e5 = dpx * slopes["fig5b"]
            e7 = dpx * slopes["fig7b"]
            r_lo = (p5 - e5) / (p7 + e7)
            r_hi = (p5 + e5) / (p7 - e7)
            print(f"  +/-{dpx}px: [{r_lo:.4f}, {r_hi:.4f}] (fig5b+/-{e5:.4f}, fig7b+/-{e7:.4f})")

    print("\n=== SAME COLOR/SYMBOL: Fig 5b black (Mg3.45...) vs Fig 7b black (Mg3.55...) ===")
    for t in TEMPS:
        if t in data["fig5b"]["black"] and t in data["fig7b"]["black"]:
            p5 = data["fig5b"]["black"][t][0]
            p7 = data["fig7b"]["black"][t][0]
            print(f"PF {t}K: fig5b_blk={p5:.4f}, fig7b_blk={p7:.4f}, ratio={p5/p7:.5f}")
        else:
            print(f"PF {t}K: fig5b_blk={t in data['fig5b']['black']}, fig7b_blk={t in data['fig7b']['black']}")

    print("\n=== SIGMA (Fig 6a blk / Fig 4a blk) ===")
    for t in TEMPS:
        if t in data["fig4a"]["black"] and t in data["fig6a"]["black"]:
            s4 = data["fig4a"]["black"][t][0]
            s6 = data["fig6a"]["black"][t][0]
            print(f"sigma {t}K: fig4a_blk={s4:.2f}, fig6a_blk={s6:.2f}, ratio={s6/s4:.5f}")

    print("\n=== SEEBECK (Fig 6b blk - Fig 4b blk, uV/K) ===")
    for t in TEMPS:
        if t in data["fig4b"]["black"] and t in data["fig6b"]["black"]:
            sb4 = data["fig4b"]["black"][t][0]
            sb6 = data["fig6b"]["black"][t][0]
            print(f"S {t}K: fig4b_blk={sb4:.2f}, fig6b_blk={sb6:.2f}, diff={sb6-sb4:+.2f}")
        else:
            print(f"S {t}K: fig4b_blk={t in data['fig4b']['black']}, fig6b_blk={t in data['fig6b']['black']}")

    print("\n=== FORMULA CROSS-CHECK PF = sigma(S/cm) * S(uV/K)^2 * 1e-7 (mW m^-1 K^-2) ===")
    for label, fs, fb, fp, col in [
        ("Mg3.55 red (Fig4/5b)", "fig4a", "fig4b", "fig5b", "red"),
        ("Mg3.45 blk (Fig4/5b)", "fig4a", "fig4b", "fig5b", "black"),
        ("Mg3.55 blk (Fig6/7b)", "fig6a", "fig6b", "fig7b", "black"),
    ]:
        for t in TEMPS:
            if t in data[fs][col] and t in data[fb][col] and t in data[fp][col]:
                sig = data[fs][col][t][0]
                see = data[fb][col][t][0]
                pf_plot = data[fp][col][t][0]
                pf_calc = sig * (see ** 2) * 1e-7
                print(f"{label} {t}K: sigma={sig:.2f}, S={see:.2f}, PF_calc={pf_calc:.4f}, PF_plot={pf_plot:.4f}, diff={pf_calc-pf_plot:+.4f}")


if __name__ == "__main__":
    main(sys.argv[1])

