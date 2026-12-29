"""Independent verification of Tam et al. (2026) ACP 26, 4289-4311 audit claims CE1-CE5.

Accepts optional argv[1] pointing to directory containing acp-26-4289-2026-f01.png (Fig. 1)
and acp-26-4289-2026-f05.png (Fig. A1) for direct red-diamond pixel measurement.
"""

import itertools
import math
import pathlib
import sys
import numpy as np
from PIL import Image


def check_ce1_ecs_sign() -> None:
    print("=== CE1: Eq. (1) ECS sign ===")
    f2x = 3.7
    for lam_eq, label in [(-1.8, "stable feedback -1.8"), (-1.2, "stable feedback -1.2")]:
        print(f"  {label}: printed F2x/lam_eq = {f2x/lam_eq:+.2f} K; -F2x/lam_eq = {-f2x/lam_eq:+.2f} K")


def check_ce2_variance() -> None:
    print("\n=== CE2: Eq. (4) and Fig. 4 variance decomposition ===")
    # 4-model, 2-CCF integer example (ddof=0)
    a1 = np.array([1.0, 2.0, 5.0, 4.0])
    a2 = np.array([3.0, 1.0, 2.0, 6.0])
    b1 = np.array([2.0, 4.0, 1.0, 5.0])
    b2 = np.array([1.0, 3.0, 2.0, 2.0])
    a = a1 + a2
    b = b1 + b2
    tot = a + b
    var_tot = float(np.var(tot))
    var_a = float(np.var(a))
    var_b = float(np.var(b))
    var_ab = float(np.var(a + b))
    cov_a1a2 = float(np.cov(a1, a2, ddof=0)[0, 1])
    cov_ab = float(np.cov(a, b, ddof=0)[0, 1])
    print(f"  2*Cov(A1, A2) = {2*cov_a1a2:.4f}, Var(A) - Var(A1) - Var(A2) = {var_a - np.var(a1) - np.var(a2):.4f}")
    print(f"  Caption residual a-(b+c) = {var_tot - (var_a + var_b):.4f}; code var_diff = {var_tot - var_ab:.4f}")
    print(f"  Difference = {((var_tot - (var_a + var_b)) - (var_tot - var_ab)):.4f} vs +2*Cov(A,B) = {2*cov_ab:.4f}")
    # NaN-mask mismatch counterexample: A=(-2,2,NaN), B=(-1,-1,2), total=(0,2,NaN)
    am = np.array([-2.0, 2.0, np.nan])
    bm = np.array([-1.0, -1.0, 2.0])
    tm = np.array([0.0, 2.0, np.nan])
    cap_res = float(np.nanvar(tm) - (np.nanvar(am) + np.nanvar(bm)))
    code_res = float(np.nanvar(tm) - np.nanvar(am + bm))
    common = ~np.isnan(am) & ~np.isnan(bm)
    cov_common = float(np.cov(am[common], bm[common], ddof=0)[0, 1])
    print(
        f"  NaN counterexample: Var(tot)={np.nanvar(tm):.1f}, Var(A)={np.nanvar(am):.1f}, "
        f"Var(B)={np.nanvar(bm):.1f}, Var(A+B)={np.nanvar(am+bm):.1f}; "
        f"cap={cap_res:.1f}, code={code_res:.1f}, diff={cap_res - code_res:.1f}, 2Cov_common={2*cov_common:.1f}"
    )


def check_ce3_table_f1() -> None:
    print("\n=== CE3: Table F1 arithmetic and subset enumeration ===")
    names = ["mod*mod", "mod*mavg", "mavg*mod", "CERES*mod", "MODIS*mod", "ISCCP*mod", "PATMOS*mod"]
    means = np.array([
        [-0.37, -0.04, 0.13, 0.29],
        [-0.34, -0.01, 0.13, 0.28],
        [-0.35,  0.01, 0.13, 0.29],
        [-0.60, -0.07, 0.13, 0.38],
        [-0.95, -0.27, 0.02, 0.35],
        [-0.61, -0.01, 0.19, 0.44],
        [-0.23,  0.23, 0.33, 0.58],
    ])
    printed_m = np.array([-0.51, -0.02, 0.15, 0.39])
    printed_s = np.array([0.24, 0.14, 0.09, 0.10])
    cols = ["AMIP", "Hist", "Fast", "Slow"]
    avg7 = means.mean(axis=0)
    sd7_0 = means.std(axis=0, ddof=0)
    print("  7-row mean (rounding +-0.005):")
    for j, c in enumerate(cols):
        ok = abs(avg7[j] - printed_m[j]) <= 0.01 + 1e-12
        print(f"    {c:4s}: {avg7[j]:+.4f} [{avg7[j]-0.005:+.4f}, {avg7[j]+0.005:+.4f}] vs printed {printed_m[j]:+.2f} (sd0={sd7_0[j]:.4f} vs {printed_s[j]:.2f}) compatible={ok}")

    for ddof in (0, 1):
        hits = []
        for k in range(2, 8):
            for comb in itertools.combinations(range(7), k):
                sub = means[list(comb)]
                m = sub.mean(axis=0)
                s = sub.std(axis=0, ddof=ddof)
                if np.all(np.abs(m - printed_m) <= 0.01 + 1e-12) and np.all(np.abs(s - printed_s) <= 0.01 + 1e-12):
                    dropped = [names[i] for i in range(7) if i not in comb]
                    hits.append((k, dropped, np.round(m, 3).tolist(), np.round(s, 3).tolist()))
        print(f"  Compatible subsets (tol=0.01, ddof={ddof}): {len(hits)}")
        for h in hits:
            print(f"    k={h[0]}, dropped={h[1]}, mean={h[2]}, sd={h[3]}")
    print(f"  Row 2 vs Row 3 Hist: {means[1,1]:+.2f} vs {means[2,1]:+.2f} (min diff after rounding >= 0.01)")


def measure_diamonds_panel(img: np.ndarray, y0: int, y1: int, x0: int, x1: int):
    """Find gridlines (+1.5 to -1.5) and red-diamond centroids for Total & EIS columns."""
    sub = img[y0:y1, x0:x1]
    # Gridlines: thin uniform light-gray rows spanning > 75% of panel width (plus 0 line slightly darker)
    is_gray = ((sub.max(axis=2) - sub.min(axis=2)) < 12) & (sub.mean(axis=2) > 120) & (sub.mean(axis=2) < 240)
    frac = is_gray.mean(axis=1)
    # Use the known uniform spacing of the 7 gridlines (+1.5, +1.0, +0.5, 0.0, -0.5, -1.0, -1.5)
    # Top and bottom axes spines are at y0 and y1, check inner horizontal lines
    g_rows = np.where(frac > 0.70)[0]
    clusters = []
    if len(g_rows):
        cur = [int(g_rows[0])]
        for r in g_rows[1:]:
            if int(r) - cur[-1] <= 4:
                cur.append(int(r))
            else:
                clusters.append(float(np.mean(cur)))
                cur = [int(r)]
        clusters.append(float(np.mean(cur)))
    # Filter to exact 0-line (darkest gray line near middle) and outer spine spacing
    if len(clusters) < 2:
        return None
    # Fit linear scale using top spine (+1.5) to bottom spine (-1.5) -> verify against 0 line
    # Actually find exact pixel rows of +1.5..-1.5 using clusters with spacing close to (y1-y0)/6
    # Better: find exact center of the 5 interior horizontal lines + 2 borders
    ys_all = sorted(clusters)
    # Keep clusters closest to median spacing
    # Top border = ~0, bottom border = ~(y1-y0)
    mid_zero = min(ys_all, key=lambda r: abs(r - 0.5 * (y1 - y0)))
    # Check median spacing from adjacent interior differences around mid_zero
    diffs = [ys_all[i + 1] - ys_all[i] for i in range(len(ys_all) - 1)]
    h_est = y1 - y0
    # Typical spacing for +1.5..-1.5 is h_est/6.3 to h_est/5.8 (if border is exactly +-1.5)
    # Estimate using 0.5-unit spacing from detected clusters matching ~h_est/6
    unit_diffs = [d for d in diffs if 0.14 * h_est <= d <= 0.19 * h_est]
    step_05 = float(np.median(unit_diffs)) if unit_diffs else h_est / 6.0
    # Fit (val -> y): val = 0 at mid_zero, val += -0.5 per +step_05
    # Verify exact pixel positions of integer/half gridlines
    val_at_y = lambda r: -(r - mid_zero) / (2.0 * step_05)

    # Red diamonds: strongly red pixels (R > 190, G < 50, B < 50)
    r_ch, g_ch, b_ch = sub[:, :, 0].astype(int), sub[:, :, 1].astype(int), sub[:, :, 2].astype(int)
    red = (r_ch > 180) & (g_ch < 60) & (b_ch < 60) & ((r_ch - g_ch) > 140)
    # Connected-component x,y centroids (simple column clustering)
    cols = np.where(red.any(axis=0))[0]
    if len(cols) == 0:
        return None
    x_groups = []
    cur = [int(cols[0])]
    for c in cols[1:]:
        if int(c) - cur[-1] <= 8:
            cur.append(int(c))
        else:
            x_groups.append(cur)
            cur = [int(c)]
    x_groups.append(cur)
    # Keep diamond-sized groups (>= 8 px wide)
    diamonds = []
    for xg in x_groups:
        if len(xg) < 6:
            continue
        ys_d, xs_d = np.where(red[:, xg[0]:xg[-1] + 1])
        if len(ys_d) < 20:
            continue
        cy = float(np.mean(ys_d))
        cx = xg[0] + float(np.mean(xs_d))
        diamonds.append((cx, val_at_y(cy)))
    return mid_zero, step_05, diamonds


def find_subpanels(img: np.ndarray):
    """Detect plot box spines (dark black horizontal/vertical rectangles) inside Fig 1 / Fig A1."""
    # Matplotlib axes spines are crisp dark lines (RGB < 50)
    dark = (img[:, :, 0] < 50) & (img[:, :, 1] < 50) & (img[:, :, 2] < 50)
    # Vertical spines span each panel; plot boxes occupy left ~75% of image width
    w_lim = int(img.shape[1] * 0.85)
    h_frac = dark[:, :w_lim].mean(axis=1)
    h_rows = np.where(h_frac > 0.55)[0]
    h_c = []
    cur = [int(h_rows[0])]
    for y in h_rows[1:]:
        if int(y) - cur[-1] <= 4:
            cur.append(int(y))
        else:
            h_c.append(int(np.mean(cur)))
            cur = [int(y)]
    h_c.append(int(np.mean(cur)))
    # Find x0, x1 on one horizontal spine
    y_test = h_c[0]
    xs = np.where(dark[y_test, :w_lim])[0]
    x0, x1 = int(xs[0]), int(xs[-1])
    panels = []
    for i in range(0, len(h_c) - 1):
        dy = h_c[i + 1] - h_c[i]
        if 200 <= dy <= 900:
            panels.append((h_c[i], h_c[i + 1], x0, x1))
    return panels


def check_ce4_figures(fig_dir: pathlib.Path) -> None:
    print("\n=== CE4: Direct pixel-centroid measurement of Fig. 1 and Fig. A1 red diamonds ===")
    for fn, labels in [
        ("acp-26-4289-2026-f01.png", ["Fig 1a (model)", "Fig 1b (CERES)", "Fig 1c (mod*avg)"]),
        ("acp-26-4289-2026-f05.png", ["Fig A1a (MODIS)", "Fig A1b (ISCCP)", "Fig A1c (PATMOS-x)", "Fig A1d (avg)"]),
    ]:
        p = fig_dir / fn
        if not p.exists():
            print(f"  [SKIP] {fn} not found")
            continue
        img = np.array(Image.open(p).convert("RGB"))
        panels = find_subpanels(img)
        print(f"  {fn}: {img.shape[1]}x{img.shape[0]}, detected {len(panels)} panels")
        for idx, (y0, y1, x0, x1) in enumerate(panels):
            if idx >= len(labels):
                break
            res = measure_diamonds_panel(img, y0, y1, x0, x1)
            if not res:
                continue
            mid0, step05, diamonds = res
            # First 4 diamonds = Total (AMIP, Hist, Fast, Slow); next 4 = SST; next 4 = EIS
            if len(diamonds) >= 12:
                tot = [d[1] for d in diamonds[0:4]]
                eis = [d[1] for d in diamonds[8:12]]
                pe_amip = eis[3] - eis[0]
                pe_hist = eis[3] - eis[1]
                pe_fast = eis[3] - eis[2]
                print(
                    f"    {labels[idx]:18s} | Total=[{tot[0]:+.2f}, {tot[1]:+.2f}, {tot[2]:+.2f}, {tot[3]:+.2f}] "
                    f"| EIS=[{eis[0]:+.2f}, {eis[1]:+.2f}, {eis[2]:+.2f}, {eis[3]:+.2f}] "
                    f"| PE(S-A, S-H, S-F)=({pe_amip:.2f}, {pe_hist:.2f}, {pe_fast:.2f}) [n={len(diamonds)}]"
                )
            else:
                print(f"    {labels[idx]:18s} | detected {len(diamonds)} diamonds (expected >=12)")


def check_ce5_smoothing() -> None:
    print("\n=== CE5: Code facts & toy 60-month smoothing bias ===")
    print(f"  Removed months in 20-year (240-mo) centered 60-mo rolling mean: 59/240 = {59/240*100:.2f}%")
    t = np.arange(240, dtype=float) / 12.0  # 20 years, monthly
    tg = 4.0 * (1.0 - np.exp(-t / 4.0))
    def slope(x, y):
        dx = x - x.mean()
        return float(np.sum(dx * (y - y.mean())) / np.sum(dx * dx))
    def roll60(a):
        return np.convolve(a, np.ones(60) / 60.0, mode="valid")
    t_sm = roll60(t)
    for name, ccf in [
        ("proportional CCF = 0.5*Tg", 0.5 * tg),
        ("linear CCF = 0.1*t", 0.1 * t),
        ("nonlinear CCF = 1-exp(-t/12)", 1.0 - np.exp(-t / 12.0)),
    ]:
        r_raw = slope(t, ccf) / slope(t, tg)
        r_sm = slope(t_sm, roll60(ccf)) / slope(t_sm, roll60(tg))
        bias = (r_sm - r_raw) / r_raw * 100.0
        print(f"  {name:30s}: trend-ratio raw={r_raw:.4f}, smth={r_sm:.4f}, bias={bias:+.2f}%")


def main() -> None:
    check_ce1_ecs_sign()
    check_ce2_variance()
    check_ce3_table_f1()
    fig_dir = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(".")
    check_ce4_figures(fig_dir)
    check_ce5_smoothing()


if __name__ == "__main__":
    main()
