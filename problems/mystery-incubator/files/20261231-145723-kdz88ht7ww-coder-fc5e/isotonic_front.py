"""Unimodal exact L1 Pool-Adjacent-Violators (PAVA) migration front estimator."""
import numpy as np


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    """Exact linear-interpolated weighted median (L1 optimum)."""
    vals = np.asarray(values, dtype=float)
    ws = np.asarray(weights, dtype=float)
    order = np.argsort(vals)
    v = vals[order]
    w = ws[order]
    total = float(np.sum(w))
    if total <= 0.0:
        return float(np.median(v))
    cdf = (np.cumsum(w) - 0.5 * w) / total
    return float(np.interp(0.5, cdf, v))


def pava_l1_exact(groups: list[list[float]], increasing: bool = True) -> np.ndarray:
    """Exact L1 (median) isotonic regression on grouped weekly cell-latitude observations."""
    sign = 1.0 if increasing else -1.0
    blocks = []
    for vals in groups:
        arr = sign * np.asarray(vals, dtype=float)
        med = weighted_median(arr, np.ones_like(arr))
        blocks.append((list(arr), med, 1))

    i = 0
    while i < len(blocks) - 1:
        if blocks[i][1] > blocks[i + 1][1]:
            merged = blocks[i][0] + blocks[i + 1][0]
            arr = np.asarray(merged, dtype=float)
            med = weighted_median(arr, np.ones_like(arr))
            blocks[i] = (merged, med, blocks[i][2] + blocks[i + 1][2])
            blocks.pop(i + 1)
            if i > 0:
                i -= 1
        else:
            i += 1

    out = []
    for _, med, cnt in blocks:
        out.extend([sign * med] * cnt)
    return np.asarray(out, dtype=float)


def fit_unimodal_isotonic_curve(
    wk_stats: dict[int, tuple[list[float], int, float]],
    grid: np.ndarray,
    peak_week: int = 31,
    min_cells: int = 3,
    smooth_sigma_days: float = 2.5,
) -> np.ndarray:
    """
    Fit a continuous annual unimodal L1-isotonic curve peaking near mid-August (week 31),
    reflecting spring northward advance through summer breeding peak followed by fall descent.
    """
    wks = sorted(w for w, (_, n, _) in wk_stats.items() if n >= min_cells)
    if not wks:
        wks = sorted(wk_stats)
    if not wks:
        return np.full_like(grid, 35.0, dtype=float)

    asc_wks = [w for w in wks if w <= peak_week]
    dsc_wks = [w for w in wks if w >= peak_week]

    xs: list[float] = []
    ys: list[float] = []

    if asc_wks:
        iso_asc = pava_l1_exact([wk_stats[w][0] for w in asc_wks], increasing=True)
        for w, y in zip(asc_wks, iso_asc):
            xs.append(w * 7.0 + 3.0)
            ys.append(float(y))

    if dsc_wks:
        iso_dsc = pava_l1_exact([wk_stats[w][0] for w in dsc_wks], increasing=False)
        for w, y in zip(dsc_wks, iso_dsc):
            if asc_wks and w == asc_wks[-1]:
                ys[-1] = max(ys[-1], float(y))
            else:
                xs.append(w * 7.0 + 3.0)
                ys.append(float(y))

    curve = np.interp(grid, np.asarray(xs, dtype=float), np.asarray(ys, dtype=float))
    if smooth_sigma_days > 0.0:
        rad = max(1, int(round(3.0 * smooth_sigma_days)))
        kernel = np.exp(-0.5 * (np.arange(-rad, rad + 1, dtype=float) / smooth_sigma_days) ** 2)
        kernel /= float(np.sum(kernel))
        curve = np.convolve(np.pad(curve, rad, mode="edge"), kernel, mode="valid")
    return curve
