"""Explicit biological Two-Generation Spring Relay + Super-Generation Fall Descent model."""
import numpy as np
from scipy.optimize import minimize


def _sigmoid(x: np.ndarray | float) -> np.ndarray | float:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -30.0, 30.0)))


def evaluate_two_gen_relay(
    doy: np.ndarray | float,
    lat0: float,
    d1: float,
    d2: float,
    t0: float,
    w0: float,
    t1: float,
    w1: float,
    lo_fa: float,
    t_fa: float,
    w_fa: float,
) -> np.ndarray | float:
    """
    Explicit multi-generation Eastern Monarch migration wave:
      - Spring Gen-0 (overwintering adults): surge from lat0 by +d1 around DOY t0, then pause
        while eggs develop to first-generation adults (~30 days).
      - Spring Gen-1 (first offspring): surge by +d2 around DOY t1 toward northern breeding ceiling
        lat_peak = lat0 + d1 + d2.
      - Fall Super-Generation (diapause): descend smoothly from lat_peak to lo_fa around DOY t_fa
        driven by declining photoperiod and corridor-specific autumn cooling.
    """
    sp = lat0 + d1 * _sigmoid((doy - t0) / max(w0, 2.0)) + d2 * _sigmoid((doy - t1) / max(w1, 2.0))
    lat_peak = lat0 + d1 + d2
    fa = lo_fa + (lat_peak - lo_fa) * _sigmoid((t_fa - doy) / max(w_fa, 2.0))
    season_blend = _sigmoid((doy - 205.0) / 10.0)
    return (1.0 - season_blend) * sp + season_blend * fa


def fit_physical_relay_curve(
    wk_stats: dict[int, tuple[list[float], int, float]],
    grid: np.ndarray,
    shared_ceiling: float,
    ceiling_lambda: float = 0.55,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Fit the 10-parameter biological migration wave via derivative-free Nelder-Mead on
    precision-weighted L1 weekly median residuals plus continental breeding-ceiling coupling.
    """
    if not wk_stats:
        default_p = np.array([25.0, 6.0, 12.0, 70.0, 6.0, 140.0, 10.0, 29.0, 285.0, 15.0], dtype=float)
        return np.asarray(evaluate_two_gen_relay(grid, *default_p), dtype=float), default_p

    xs = []
    ys = []
    ws = []
    for w, (lats, n, eff_sd) in sorted(wk_stats.items()):
        xs.append(w * 7.0 + 3.0)
        ys.append(float(np.median(lats)))
        # Inverse standard error of weekly sample median: sqrt(n) / eff_sd
        ws.append(float(np.sqrt(n)) / eff_sd)

    xs_arr = np.asarray(xs, dtype=float)
    ys_arr = np.asarray(ys, dtype=float)
    ws_arr = np.asarray(ws, dtype=float)
    ws_sum = float(np.sum(ws_arr))

    def objective(params: np.ndarray) -> float:
        lat0, d1, d2, t0, w0, t1, w1, lo_fa, t_fa, w_fa = params
        hi = lat0 + d1 + d2
        if not (18.0 <= lat0 <= 32.0 and 0.0 <= d1 <= 15.0 and 2.0 <= d2 <= 22.0 and 38.0 <= hi <= 49.0):
            return 1e6
        if not (50.0 <= t0 <= 105.0 and 2.0 <= w0 <= 25.0 and 110.0 <= t1 <= 170.0 and 2.0 <= w1 <= 25.0):
            return 1e6
        if not (18.0 <= lo_fa <= 34.0 and 235.0 <= t_fa <= 330.0 and 3.0 <= w_fa <= 40.0):
            return 1e6
        pred = evaluate_two_gen_relay(xs_arr, *params)
        l1_err = float(np.sum(ws_arr * np.abs(pred - ys_arr)) / ws_sum)
        return l1_err + ceiling_lambda * abs(hi - shared_ceiling)

    init = np.array([25.0, 6.0, 12.5, 70.0, 6.0, 140.0, 10.0, 29.0, 285.0, 15.0], dtype=float)
    res = minimize(objective, init, method="Nelder-Mead", options={"maxiter": 2500})
    curve = np.asarray(evaluate_two_gen_relay(grid, *res.x), dtype=float)
    return curve, np.asarray(res.x, dtype=float)
