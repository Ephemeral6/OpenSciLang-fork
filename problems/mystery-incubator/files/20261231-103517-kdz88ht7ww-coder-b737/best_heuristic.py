"""Spatially deduplicated, corridor-aware exact L1 isotonic (PAVA) Monarch migration navigator."""
import datetime
from collections import defaultdict
import numpy as np


def _lon_to_band(lon: float) -> str:
    if lon < -95.0:
        return "plains_texas"
    if lon < -85.0:
        return "midwest"
    return "east_coast"


def _weighted_median_interp(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    v = values[order]
    w = weights[order]
    total = float(np.sum(w))
    if total <= 0.0:
        return float(np.median(v))
    cdf = (np.cumsum(w) - 0.5 * w) / total
    return float(np.interp(0.5, cdf, v))


def _pava_l1_exact(groups: list[list[float]], increasing: bool = True) -> np.ndarray:
    """Exact L1 (median) isotonic regression directly on observed weekly cell-latitude groups."""
    sign = 1.0 if increasing else -1.0
    blocks = []
    for vals in groups:
        arr = sign * np.asarray(vals, dtype=float)
        med = _weighted_median_interp(arr, np.ones_like(arr))
        blocks.append((list(arr), med, 1))
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][1] > blocks[i + 1][1]:
            merged = blocks[i][0] + blocks[i + 1][0]
            arr = np.asarray(merged, dtype=float)
            med = _weighted_median_interp(arr, np.ones_like(arr))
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


class MonarchNavigator:
    def __init__(self, smooth_sigma_days: float = 3.0):
        self.smooth_sigma_days = float(smooth_sigma_days)
        self.curves = {}
        self.global_curves = {}

    def _fit_curve(self, week_groups: dict[int, list[float]], season: str):
        doy_grid = np.arange(45, 200, dtype=float) if season == "spring" else np.arange(200, 350, dtype=float)
        wks = sorted(w for w, vals in week_groups.items() if vals)
        if not wks:
            return doy_grid, np.full_like(doy_grid, 35.0)
        xs = np.asarray([w * 7.0 + 3.0 for w in wks], dtype=float)
        groups = [week_groups[w] for w in wks]
        iso = _pava_l1_exact(groups, increasing=(season == "spring"))
        vals = np.interp(doy_grid, xs, iso)
        if self.smooth_sigma_days > 0.0:
            rad = max(1, int(round(3.0 * self.smooth_sigma_days)))
            kernel = np.exp(-0.5 * (np.arange(-rad, rad + 1, dtype=float) / self.smooth_sigma_days) ** 2)
            kernel /= np.sum(kernel)
            padded = np.pad(vals, rad, mode="edge")
            vals = np.convolve(padded, kernel, mode="valid")
        return doy_grid, vals

    def fit(self, train_records: list[dict]) -> None:
        band_cells = defaultdict(list)
        central_cells = defaultdict(list)
        global_cells = defaultdict(list)
        spring_months = {3, 4, 5, 6}
        fall_months = {8, 9, 10, 11}

        for r in train_records:
            m = int(r["month"])
            if m in spring_months:
                season = "spring"
            elif m in fall_months:
                season = "fall"
            else:
                continue
            try:
                doy = datetime.date(int(r["year"]), m, int(r["day"])).timetuple().tm_yday
            except Exception:
                continue
            lat = float(r["lat"])
            lon = float(r["lon"])
            week_bin = doy // 7
            cell = (int(np.floor(lat)), int(np.floor(lon)))
            band = _lon_to_band(lon)
            band_cells[(season, band, week_bin, cell)].append(lat)
            global_cells[(season, week_bin, cell)].append(lat)
            if lon < -85.0:
                central_cells[(season, week_bin, cell)].append(lat)

        by_sbw = defaultdict(lambda: defaultdict(list))
        for (season, band, week_bin, _), lats in band_cells.items():
            by_sbw[(season, band)][week_bin].append(float(np.median(lats)))

        by_cw = defaultdict(lambda: defaultdict(list))
        for (season, week_bin, _), lats in central_cells.items():
            by_cw[season][week_bin].append(float(np.median(lats)))

        by_sw = defaultdict(lambda: defaultdict(list))
        for (season, week_bin, _), lats in global_cells.items():
            by_sw[season][week_bin].append(float(np.median(lats)))

        self.curves = {}
        self.global_curves = {}
        for season in ("spring", "fall"):
            self.global_curves[season] = self._fit_curve(by_sw[season], season)
            central_curve = self._fit_curve(by_cw[season], season)
            for band in ("plains_texas", "midwest", "east_coast"):
                wg = by_sbw.get((season, band), {})
                total_cells = sum(len(v) for v in wg.values())
                if band == "plains_texas":
                    self.curves[(season, band)] = central_curve
                elif total_cells >= 10:
                    self.curves[(season, band)] = self._fit_curve(wg, season)
                else:
                    self.curves[(season, band)] = self.global_curves[season]

    def predict_latitude(self, doy: int, lon_band: str, season: str) -> float:
        grid, vals = self.curves.get(
            (season, lon_band),
            self.global_curves.get(season, (np.array([1.0, 366.0]), np.array([35.0, 35.0]))),
        )
        return float(np.clip(np.interp(float(doy), grid, vals), 18.0, 52.0))
