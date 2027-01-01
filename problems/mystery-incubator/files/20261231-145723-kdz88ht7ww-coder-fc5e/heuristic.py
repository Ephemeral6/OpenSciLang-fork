"""
Monarch Butterfly Cross-Year Migration Front Navigator (Pure-Code HL v2).

Combines three explicit scientific components:
  1. Exact corridor geometry (-92W / -82W flyway boundaries) & 1-degree spatial deduplication.
  2. Nonparametric unimodal exact L1 isotonic front (peaking near mid-August summer core).
  3. Biological Two-Generation Spring Relay + Super-Generation Fall Descent coupled to the
     continental northern breeding ceiling (~43N), fused via Empirical Bayes median precision
     (prec = n / eff_sd^2) so bimodal high-IQR resident-contaminated weeks shrink cleanly
     toward the continental migratory wave.
"""
import sys
from pathlib import Path
import numpy as np

_SYS_DIR = str(Path(__file__).resolve().parent)
if _SYS_DIR not in sys.path:
    sys.path.insert(0, _SYS_DIR)

from corridor_geometry import (  # noqa: E402
    CORRIDORS,
    compute_local_precision_profile,
    compute_weekly_dispersion,
    deduplicate_weekly_cells,
    estimate_continental_ceiling,
)
from isotonic_front import fit_unimodal_isotonic_curve  # noqa: E402
from phenology_relay import fit_physical_relay_curve  # noqa: E402


class MonarchNavigator:
    def __init__(
        self,
        prior_precision: float = 1.0,
        ceiling_lambda: float = 0.55,
        iqr_floor: float = 2.5,
        min_pava_cells: int = 3,
        peak_week: int = 31,
        smooth_sigma_days: float = 2.5,
    ):
        self.prior_precision = float(prior_precision)
        self.ceiling_lambda = float(ceiling_lambda)
        self.iqr_floor = float(iqr_floor)
        self.min_pava_cells = int(min_pava_cells)
        self.peak_week = int(peak_week)
        self.smooth_sigma_days = float(smooth_sigma_days)

        self.grid = np.arange(50, 330, dtype=float)
        self.curves: dict[str, np.ndarray] = {}
        self.global_curve: np.ndarray = np.full_like(self.grid, 35.0)
        self.physical_params: dict[str, np.ndarray] = {}
        self.continental_ceiling: float = 43.0

    def fit(self, train_records: list[dict]) -> None:
        bw_cells = deduplicate_weekly_cells(train_records)
        self.continental_ceiling = estimate_continental_ceiling(bw_cells)

        # Build fallback global curve across all corridors
        global_cells: dict[int, set[tuple[int, int]]] = {}
        for (_, w), cs in bw_cells.items():
            global_cells.setdefault(w, set()).update(cs)
        global_bw = {("global", w): cs for w, cs in global_cells.items()}
        g_stats = compute_weekly_dispersion(global_bw, "global", iqr_floor=self.iqr_floor)
        self.global_curve = fit_unimodal_isotonic_curve(
            g_stats,
            self.grid,
            peak_week=self.peak_week,
            min_cells=self.min_pava_cells,
            smooth_sigma_days=self.smooth_sigma_days,
        )

        self.curves = {}
        self.physical_params = {}
        for band in CORRIDORS:
            wk_stats = compute_weekly_dispersion(bw_cells, band, iqr_floor=self.iqr_floor)
            total_cells = sum(n for _, n, _ in wk_stats.values())
            if total_cells < 10:
                self.curves[band] = self.global_curve.copy()
                continue

            pava_curve = fit_unimodal_isotonic_curve(
                wk_stats,
                self.grid,
                peak_week=self.peak_week,
                min_cells=self.min_pava_cells,
                smooth_sigma_days=self.smooth_sigma_days,
            )
            phys_curve, phys_p = fit_physical_relay_curve(
                wk_stats,
                self.grid,
                shared_ceiling=self.continental_ceiling,
                ceiling_lambda=self.ceiling_lambda,
            )
            self.physical_params[band] = phys_p

            # Empirical Bayes precision-weighted fusion:
            # w_emp(d) = prec(d) / (prec(d) + prior_precision)
            prec = compute_local_precision_profile(wk_stats, self.grid, kernel_sigma_days=5.0)
            w_emp = prec / (prec + self.prior_precision)
            self.curves[band] = w_emp * pava_curve + (1.0 - w_emp) * phys_curve

    def predict_latitude(self, doy: int, lon_band: str, season: str) -> float:
        vals = self.curves.get(lon_band, self.global_curve)
        return float(np.clip(np.interp(float(doy), self.grid, vals), 18.0, 52.0))
