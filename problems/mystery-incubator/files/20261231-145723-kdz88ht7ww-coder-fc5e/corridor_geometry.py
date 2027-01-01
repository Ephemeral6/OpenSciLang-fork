"""Corridor geometry, 1-degree spatial deduplication, and median-precision statistics."""
import datetime
from collections import defaultdict
import numpy as np

CORRIDORS = ("plains_texas", "midwest", "east_coast")
VALID_MONTHS = {3, 4, 5, 6, 8, 9, 10, 11}


def lon_to_band(lon: float) -> str:
    """Classify Eastern North America longitude into the three migration flyway corridors."""
    if lon > -82.0:
        return "east_coast"
    if lon >= -92.0:
        return "midwest"
    return "plains_texas"


def deduplicate_weekly_cells(records: list[dict]) -> dict[tuple[str, int], set[tuple[int, int]]]:
    """Perform 1-degree spatial grid deduplication per (corridor, week_bin)."""
    bw_cells: dict[tuple[str, int], set[tuple[int, int]]] = defaultdict(set)
    for r in records:
        m = int(r["month"])
        if m not in VALID_MONTHS:
            continue
        try:
            doy = datetime.date(int(r["year"]), m, int(r["day"])).timetuple().tm_yday
        except Exception:
            continue
        lat = float(r["lat"])
        lon = float(r["lon"])
        band = lon_to_band(lon)
        week_bin = doy // 7
        cell = (round(lat), round(lon))
        bw_cells[(band, week_bin)].add(cell)
    return bw_cells


def compute_weekly_dispersion(
    bw_cells: dict[tuple[str, int], set[tuple[int, int]]],
    band: str,
    iqr_floor: float = 2.5,
) -> dict[int, tuple[list[float], int, float]]:
    """
    For a corridor, compute per-week cell latitudes, cell count, and robust spread eff_sd.

    High-IQR weeks (e.g., summer bimodal mixing of Texas/Mexico residents with northern
    migratory fronts) naturally yield larger eff_sd and lower asymptotic median precision.
    """
    stats: dict[int, tuple[list[float], int, float]] = {}
    for (bb, w), cells in bw_cells.items():
        if bb != band or not cells:
            continue
        lats = [float(c[0]) for c in cells]
        n = len(lats)
        if n >= 4:
            iqr = float(np.percentile(lats, 75) - np.percentile(lats, 25))
            eff_sd = max(iqr / 1.349, iqr_floor)
        else:
            eff_sd = max(6.0, iqr_floor)
        stats[w] = (lats, n, eff_sd)
    return stats


def compute_local_precision_profile(
    wk_stats: dict[int, tuple[list[float], int, float]],
    grid: np.ndarray,
    kernel_sigma_days: float = 5.0,
) -> np.ndarray:
    """
    Evaluate continuous local asymptotic precision of the empirical weekly median:
        prec(d) = sum_w (n_w / eff_sd_w^2) * exp(-0.5 * ((d - d_w) / sigma)^2)
    """
    prec = np.zeros_like(grid, dtype=float)
    for w, (_, n, eff_sd) in wk_stats.items():
        d_w = w * 7.0 + 3.0
        w_prec = float(n) / (eff_sd * eff_sd)
        prec += w_prec * np.exp(-0.5 * ((grid - d_w) / kernel_sigma_days) ** 2)
    return prec


def estimate_continental_ceiling(
    bw_cells: dict[tuple[str, int], set[tuple[int, int]]],
) -> float:
    """
    Estimate the shared Eastern North America summer breeding ceiling latitude
    from peak-summer flyway observations (late June through mid-August).
    """
    summer_meds = []
    for band in ("midwest", "east_coast"):
        for w in (22, 23, 24, 30, 31):
            cs = bw_cells.get((band, w), set())
            if len(cs) >= 5:
                summer_meds.append(float(np.median([c[0] for c in cs])))
    cs_pl = bw_cells.get(("plains_texas", 31), set())
    if len(cs_pl) >= 3:
        summer_meds.append(float(np.median([c[0] for c in cs_pl])))
    if not summer_meds:
        return 43.0
    return float(np.percentile(summer_meds, 60))
