"""Independent pixel measurements on Meng et al. (2021) Fig. 3 and Fig. 4c web PNGs.
Zero network calls, zero hardcoded local paths (accepts CLI args).
"""
import sys
import numpy as np
from PIL import Image


def detect_axes_box(gray, region):
    # region = (x0, x1, y0, y1) inclusive search box
    x0, x1, y0, y1 = region
    sub = gray[y0:y1, x0:x1]
    dark = sub < 100
    row_frac = dark.mean(axis=1)
    col_frac = dark.mean(axis=0)
    ys = np.where(row_frac > 0.5)[0]
    xs = np.where(col_frac > 0.5)[0]
    return x0 + int(xs[0]), x0 + int(xs[-1]), y0 + int(ys[0]), y0 + int(ys[-1])


def measure_fig3(path):
    img = np.array(Image.open(path).convert("RGB"))
    h, w, _ = img.shape
    gray = img.mean(axis=2)
    # Approximate quadrants for (a) top-left, (b) top-right, (c) bottom-center
    regions = [
        ("a", (0, w // 2, 0, h // 2)),
        ("b", (w // 2, w, 0, h // 2)),
        ("c", (w // 4, 3 * w // 4, h // 2, h)),
    ]
    print(f"=== Fig 3 ({w}x{h}) blue-ink means ===")
    for name, reg in regions:
        l, r, t, b = detect_axes_box(gray, reg)
        # Exclude top legend band? No, points are pure blue (B > 150, R < 100, G < 100)
        box = img[t + 2 : b - 2, l + 2 : r - 2]
        blue = (box[:, :, 2] > 150) & (box[:, :, 0] < 90) & (box[:, :, 1] < 90)
        ys, xs = np.where(blue)
        x_vals = (xs + 2) / (r - l) * 0.6
        y_vals = (1.0 - (ys + 2) / (b - t)) * 0.6
        print(f"  {name}: box=({l},{r},{t},{b}) px={len(xs)} x_mean={x_vals.mean():.4f} y_mean={y_vals.mean():.4f}")


def measure_fig4c(path):
    img = np.array(Image.open(path).convert("RGB"))
    h, w, _ = img.shape
    gray = img.mean(axis=2)
    # Panel c is bottom third
    l, r, t, b = detect_axes_box(gray, (0, w, int(h * 0.70), h))
    print(f"\n=== Fig 4c ({w}x{h}) box=({l},{r},{t},{b}) height={b-t} px (1 px ~ {1.0/(b-t):.5f} R) ===")
    months = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    # Classify 6 series colors inside each month's 6 slots (order: NEM, NCM, SCM, SWH, NWA, QTP)
    series = ["NEM", "NCM", "SCM", "SWH", "NWA", "QTP"]
    # Find legend swatch RGBs just above panel c
    crop = img[t + 1 : b - 1, l + 1 : r - 1].astype(np.int16)
    ch, cw, _ = crop.shape
    # Sample approximate colors from legend row between y = t - 90 and t - 20
    # Better: use Euclidean distance to empirically sampled dominant non-white, non-gray RGB centers
    # Colors in Meng Fig 4c:
    # NEM green, NCM orange, SCM cyan/light-blue, SWH blue, NWA brown, QTP red
    # Let's detect the 6 legend swatches left-to-right above Panel c automatically!
    leg = img[t - int(h * 0.06) : t - 5, l:r]
    sat = leg.max(axis=2).astype(int) - leg.min(axis=2).astype(int)
    col_sat = (sat > 40).sum(axis=0)
    # Group contiguous active x columns as swatches
    active = np.where(col_sat > 5)[0]
    swatches = []
    if len(active) > 0:
        cur = [active[0]]
        for x in active[1:]:
            if x - cur[-1] <= 3:
                cur.append(x)
            else:
                if len(cur) >= 4:
                    swatches.append(cur)
                cur = [x]
        if len(cur) >= 4:
            swatches.append(cur)
    ref_colors = []
    for sw in swatches[:6]:
        blk = leg[:, sw]
        sm = (blk.max(axis=2).astype(int) - blk.min(axis=2).astype(int)) > 40
        ref_colors.append(np.median(blk[sm], axis=0))
    print("Detected legend swatch RGBs:", [np.round(c).astype(int).tolist() for c in ref_colors])
    if len(ref_colors) != 6:
        print("ERROR: expected 6 legend swatches")
        return

    ref_arr = np.array(ref_colors, dtype=np.float32)
    # Classify saturated pixels in panel c
    crop_f = crop.astype(np.float32)
    crop_sat = crop.max(axis=2) - crop.min(axis=2)
    mask_sat = crop_sat > 35

    below_64 = []
    below_61 = []
    for m_idx, m_name in enumerate(months):
        mx0 = int(round(m_idx * cw / 12.0))
        mx1 = int(round((m_idx + 1) * cw / 12.0))
        # Within month, 6 boxes are evenly spaced inside [mx0, mx1] with small side margins
        sub = crop_f[:, mx0:mx1]
        sub_sat = mask_sat[:, mx0:mx1]
        sw_w = mx1 - mx0
        row_tops = {}
        # Find each series inside its slot (with gentle slot prior so neighboring pixels don't bleed)
        for s_idx, s_name in enumerate(series):
            # Slot covers roughly (s_idx+0.5)/6 +/- 0.12 of month width (excluding outer grid margin ~0.08)
            cx = int(round(sw_w * (0.09 + (s_idx + 0.5) * 0.82 / 6.0)))
            hw = max(4, int(round(sw_w * 0.065)))
            sx0 = max(0, cx - hw)
            sx1 = min(sw_w, cx + hw)
            patch = sub[:, sx0:sx1]
            psat = sub_sat[:, sx0:sx1]
            if psat.sum() == 0:
                row_tops[s_name] = float("nan")
                continue
            ys, xs = np.where(psat)
            pix = patch[ys, xs]
            dists = np.linalg.norm(pix[:, None, :] - ref_arr[None, :, :], axis=2)
            nearest = dists.argmin(axis=1)
            # Accept pixels whose closest color is this series and within dist 85
            keep = (nearest == s_idx) & (dists[np.arange(len(pix)), s_idx] < 85)
            if not keep.any():
                # Fallback: check any distance < 85 near slot center
                keep = dists[:, s_idx] < 100
            top_y = int(ys[keep].min()) + 1  # relative to panel top t
            r_val = 1.0 - top_y / float(b - t)
            row_tops[s_name] = r_val
            if r_val < 0.64:
                below_64.append((m_name, s_name, round(r_val, 4)))
            if r_val <= 0.610:
                below_61.append((m_name, s_name, round(r_val, 4)))
        s_str = " ".join(f"{k}:{row_tops[k]:.3f}" for k in series)
        print(f"  {m_name}: {s_str}")

    print(f"\nWhisker top < 0.64: {len(below_64)} / 72")
    print("  <= 0.610:", len(below_61), below_61)
    print("  (0.610, 0.64):", len(below_64) - len(below_61), [x for x in below_64 if x[2] > 0.610])


if __name__ == "__main__":
    measure_fig3(sys.argv[1])
    measure_fig4c(sys.argv[2])
