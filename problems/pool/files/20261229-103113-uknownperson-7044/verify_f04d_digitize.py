"""Independent digitization of Figs. 6, 7, 8 from official Copernicus PNGs (os-19-629-2023)."""

import pathlib, sys
import numpy as np
from PIL import Image


def find_panels(img: np.ndarray):
    h, w, _ = img.shape
    gray = img.mean(axis=2)
    is_border = ((img.max(axis=2) - img.min(axis=2)) < 12) & (gray > 155) & (gray < 235)
    # Find vertical spine columns spanning > 65% of the entire figure height (immune to labels)
    v_frac = is_border.mean(axis=0)
    v_cols = np.where(v_frac > 0.65)[0]
    # Leftmost cluster = left spine x0, rightmost cluster = right spine x1
    left_c = [int(v_cols[0])]
    for x in v_cols[1:]:
        if int(x) - left_c[-1] <= 5:
            left_c.append(int(x))
        else:
            break
    right_c = [int(v_cols[-1])]
    for x in reversed(v_cols[:-1]):
        if right_c[-1] - int(x) <= 5:
            right_c.append(int(x))
        else:
            break
    x0, x1 = int(np.mean(left_c)), int(np.mean(right_c))
    # Inside [x0, x1], detect vertical border runs (top/bottom of each panel)
    span_border = is_border[:, x0 + 5:x1 - 5].mean(axis=1) > 0.72
    # Panels are intervals between consecutive horizontal borders with height > 200 px
    h_rows = np.where(span_border)[0]
    h_clusters = []
    cur = [int(h_rows[0])]
    for y in h_rows[1:]:
        if int(y) - cur[-1] <= 5:
            cur.append(int(y))
        else:
            h_clusters.append(int(np.mean(cur)))
            cur = [int(y)]
    h_clusters.append(int(np.mean(cur)))
    # Pair borders that are 400-550 px apart (panel heights are ~480-490 px)
    panels = []
    for i in range(len(h_clusters) - 1):
        dy = h_clusters[i + 1] - h_clusters[i]
        if 350 <= dy <= 550:
            panels.append((h_clusters[i], h_clusters[i + 1], x0, x1))
    return panels


def find_tick_rows_from_left_axis(img: np.ndarray, y0: int, y1: int, x0: int):
    """Find exact y-tick marks just outside the left spine of a panel (immune to legends/curves)."""
    # Matplotlib ticks stick out ~6-15 px left of x0 as dark horizontal dashes
    strip = img[y0 + 3:y1 - 3, max(0, x0 - 14):x0 - 2]
    dark = (strip[:, :, 0] < 90) & (strip[:, :, 1] < 90) & (strip[:, :, 2] < 90)
    hits = np.where(dark.mean(axis=1) > 0.5)[0]
    if len(hits) == 0:
        return []
    clusters = []
    cur = [int(hits[0])]
    for y in hits[1:]:
        if int(y) - cur[-1] <= 5:
            cur.append(int(y))
        else:
            clusters.append(y0 + 3 + float(np.mean(cur)))
            cur = [int(y)]
    clusters.append(y0 + 3 + float(np.mean(cur)))
    return clusters


def find_grid_rows(img: np.ndarray, y0: int, y1: int, x0: int, x1: int):
    sub = img[y0 + 8:y1 - 8, x0 + 12:x1 - 12]
    gray = sub.mean(axis=2)
    is_grid = ((sub.max(axis=2) - sub.min(axis=2)) < 12) & (gray > 170) & (gray < 238)
    frac = is_grid.mean(axis=1)
    ys = np.where(frac > 0.50)[0]
    if len(ys) == 0:
        return []
    clusters = []
    cur = [int(ys[0])]
    for y in ys[1:]:
        if int(y) - cur[-1] <= 5:
            cur.append(int(y))
        else:
            clusters.append(y0 + 8 + float(np.mean(cur)))
            cur = [int(y)]
    clusters.append(y0 + 8 + float(np.mean(cur)))
    return clusters


def find_beige_hw_cols(img: np.ndarray, y0: int, y1: int, x0: int, x1: int):
    """Detect heatwave shaded vertical bands (pale beige: R > G > B slightly)."""
    sub = img[y0 + 10:y1 - 10, x0:x1 + 1].astype(float)
    r, g, b = sub[:, :, 0], sub[:, :, 1], sub[:, :, 2]
    is_beige = (r > 240) & (g > 235) & (b < 238) & ((r - b) > 10)
    return is_beige.mean(axis=0) > 0.35


def extract_black_curve(img: np.ndarray, y0: int, y1: int, x0: int, x1: int, excl_boxes=()):
    sub = img[y0:y1 + 1, x0:x1 + 1]
    mask = (sub[:, :, 0] < 70) & (sub[:, :, 1] < 70) & (sub[:, :, 2] < 70)
    mask[:4, :] = False
    mask[-4:, :] = False
    mask[:, :4] = False
    mask[:, -4:] = False
    for (rx0, rx1, ry0, ry1) in excl_boxes:
        mask[max(0, ry0):min(mask.shape[0], ry1), max(0, rx0):min(mask.shape[1], rx1)] = False
    ys = np.full(mask.shape[1], np.nan, dtype=float)
    for col in range(mask.shape[1]):
        rr = np.where(mask[:, col])[0]
        if len(rr) > 0:
            ys[col] = y0 + float(np.mean(rr))
    return ys, mask


def run_fig(path: pathlib.Path, label: str, grid_maps, expected_summer_note: str):
    img = np.array(Image.open(path).convert("RGB"))
    panels = find_panels(img)
    print(f"\n=== {label} ({path.name}) — {expected_summer_note} ===")
    assert len(panels) == 4, f"Expected 4 panels, got {len(panels)}"

    res = {}
    for pi, pname in [(0, "a"), (1, "b")]:
        y0, y1, x0, x1 = panels[pi]
        # Use explicit tick rows matched to grid_maps
        gy, gv = grid_maps[pi]
        m, b = np.polyfit(gy, gv, 1)
        resid = float(np.max(np.abs(m * np.array(gy) + b - np.array(gv))))
        pw = x1 - x0 + 1
        ph = y1 - y0 + 1
        excl = [(int(pw * 0.67), pw, 0, int(ph * 0.22))] if pi == 0 else []
        ys, mask = extract_black_curve(img, y0, y1, x0, x1, excl_boxes=excl)
        valid = np.where(~np.isnan(ys))[0]
        span = np.arange(valid[0], valid[-1] + 1)
        vals = m * ys[span] + b
        # Linearly interpolate across small gaps (e.g., where colored curves overplot the black line)
        nan_mask = np.isnan(vals)
        if nan_mask.any() and (~nan_mask).any():
            xi = np.arange(len(vals))
            vals_interp = np.interp(xi, xi[~nan_mask], vals[~nan_mask])
        else:
            vals_interp = vals
        summer_mean = float(np.nanmean(vals_interp))
        hw_mask = find_beige_hw_cols(img, y0, y1, x0, x1)[span]
        hw_mean = float(np.nanmean(vals_interp[hw_mask])) if hw_mask.any() else float("nan")
        cov_n = int(np.sum(~nan_mask))
        # Legend-zone safety check for panel (a)
        extra = ""
        if pi == 0:
            right_vals = m * ys[int(pw * 0.67):] + b
            rmax = float(np.nanmax(right_vals)) if np.any(~np.isnan(right_vals)) else float("nan")
            cut_val = float(m * (y0 + int(ph * 0.22)) + b)
            extra = f" | excl_y={cut_val:.1f}, max_curve_below={rmax:.1f}"
        print(
            f"  ({pname}) summer={summer_mean:.2f} W m-2, hw_band={hw_mean:.2f} W m-2, "
            f"cols={cov_n}/{len(span)} ({100*cov_n/len(span):.2f}%), fit_resid={resid:.3f}{extra}"
        )
        res[pname] = summer_mean

    # Panel (c): upper dashed curve endpoint
    y0, y1, x0, x1 = panels[2]
    gy_c, gv_c = grid_maps[2]
    mc, bc = np.polyfit(gy_c, gv_c, 1)
    # Last 140 pixels inside panel, take topmost dark pixel (dashed curve terminates ~75 px before x1)
    sub_c = img[y0 + 5:y1 - 5, x1 - 140:x1 - 5]
    dark_c = (sub_c[:, :, 0] < 70) & (sub_c[:, :, 1] < 70) & (sub_c[:, :, 2] < 70)
    top_ys = [y0 + 5 + int(np.where(dark_c[:, c])[0][0]) for c in range(dark_c.shape[1]) if np.any(dark_c[:, c])]
    c_end = float(mc * min(top_ys) + bc)

    # Panel (d): black line endpoint
    y0, y1, x0, x1 = panels[3]
    gy_d, gv_d = grid_maps[3]
    md, bd = np.polyfit(gy_d, gv_d, 1)
    pw = x1 - x0 + 1
    ph = y1 - y0 + 1
    ys_d, _ = extract_black_curve(img, y0, y1, x0, x1, excl_boxes=[(0, int(pw * 0.72), 0, int(ph * 0.35))])
    tail = ys_d[-140:]
    tail = tail[~np.isnan(tail)]
    d_end = float(md * np.min(tail) + bd)
    ratio = d_end / c_end
    print(f"  (c) dashed end={c_end:.2f} C | (d) black end={d_end:.2f} C | d/c={ratio:.4f} -> implied anom={ratio*res['a']:.2f} W m-2")


def main() -> None:
    base = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(".")
    # Exact grid line pixels from find_grid_rows (verified visually against axis labels)
    run_fig(
        base / "os-19-629-2023-f06.png",
        "EC (Fig. 6)",
        [
            ([188.5, 329.0, 471.0], [200.0, 100.0, 0.0]),
            ([753.5, 1011.5], [100.0, -100.0]),
            ([1407.0, 1650.5], [5.0, -5.0]),
            ([1840.5, 2065.0, 2165.0], [4.0, 2.0, 1.0]),
        ],
        "text anomaly = 52 W m-2",
    )
    run_fig(
        base / "os-19-629-2023-f07.png",
        "BB (Fig. 7)",
        [
            ([178.5, 345.5, 513.0], [200.0, 100.0, 0.0]),
            ([781.0, 1060.5], [100.0, -100.0]),
            ([1388.5, 1616.0], [10.0, -10.0]),
            ([1840.5, 2063.0, 2161.0, 2260.0], [8.0, 4.0, 2.0, 0.0]),
        ],
        "text anomaly = 47 W m-2",
    )
    run_fig(
        base / "os-19-629-2023-f08.png",
        "NWM (Fig. 8)",
        [
            ([235.0, 355.0, 475.0], [100.0, 0.0, -100.0]),
            ([663.5, 785.0, 1031.0], [200.0, 100.0, -100.0]),
            ([1244.0, 1370.0, 1621.0], [20.0, 10.0, -10.0]),
            ([1822.5, 1971.5, 2113.0, 2257.0], [15.0, 10.0, 5.0, 0.0]),
        ],
        "text CTL = 125 W m-2, text anomaly = 125 W m-2",
    )


if __name__ == "__main__":
    main()
