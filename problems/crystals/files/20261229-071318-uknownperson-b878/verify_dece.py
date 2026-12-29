#!/usr/bin/env python3
"""Independent verification of 20261226-114750-gavinnull-dece.

Standalone implementation (does NOT import or execute find.py, limits.py, or
check_ten.py). Checks:
1. Ten-direction sharpness claim on ten.json using 80-digit mpmath.iv interval
   arithmetic (exact squared dot-product comparisons against rigorous cos bounds).
2. Exact rational geometry inequality margins at b* = 1.017, 1.0174, 1.020.
3. Independent re-implementation of the degree-80, scale-2 LP sensitivity
   variants (base, far_all_zero, noI, noI_w, m9, m11, ord2, z15, short_half,
   b0999, Y1020, a0940) and dual pair distribution check.
"""

from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path
from warnings import filterwarnings

import numpy as np
from mpmath import iv
from scipy.optimize import OptimizeWarning, linprog

filterwarnings("ignore", message="Unrecognized options detected", category=OptimizeWarning)

REPO_ROOT = Path(__file__).resolve().parents[4]
TEN_FILE = REPO_ROOT / "problems/crystals/files/20261226-114750-gavinnull-dece/ten.json"


def check_ten_directions() -> None:
    print("=== 1. Ten-direction sharpness (ten.json) ===")
    iv.dps = 80
    vecs = json.loads(TEN_FILE.read_text(encoding="utf-8"))
    assert len(vecs) == 10
    for v in vecs:
        assert len(v) == 3 and all(isinstance(c, int) for c in v)
        assert v[0] * v[0] + v[1] * v[1] + v[2] * v[2] > 0

    def cos_deg_iv(deg_q: Fraction) -> iv.mpf:
        rad = iv.mpf(deg_q.numerator) / iv.mpf(deg_q.denominator) * iv.pi / 180
        return iv.cos(rad)

    def test_window(a_lo: Fraction, a_hi: Fraction, b_lo: Fraction) -> tuple[bool, int, int, int]:
        # Returns (all_ok, n_near, n_far, n_fail)
        c_alo = cos_deg_iv(a_lo)  # > 0
        c_ahi = cos_deg_iv(a_hi)  # > 0
        c_blo = cos_deg_iv(b_lo)  # < 0
        n_near = n_far = n_fail = 0
        for i in range(10):
            ui = vecs[i]
            ni2 = ui[0] ** 2 + ui[1] ** 2 + ui[2] ** 2
            for j in range(i + 1, 10):
                vj = vecs[j]
                nj2 = vj[0] ** 2 + vj[1] ** 2 + vj[2] ** 2
                dot = ui[0] * vj[0] + ui[1] * vj[1] + ui[2] * vj[2]
                lhs = iv.mpf(dot * dot)
                denom = iv.mpf(ni2 * nj2)
                if dot > 0:
                    # need c_ahi <= cos <= c_alo => c_ahi^2 * denom <= dot^2 <= c_alo^2 * denom
                    hi_ok = lhs.b <= (c_alo * c_alo * denom).a
                    lo_ok = lhs.a >= (c_ahi * c_ahi * denom).b
                    if hi_ok and lo_ok:
                        n_near += 1
                    else:
                        n_fail += 1
                else:
                    # need cos <= c_blo < 0 => dot^2 >= c_blo^2 * denom
                    if lhs.a >= (c_blo * c_blo * denom).b:
                        n_far += 1
                    else:
                        n_fail += 1
        return n_fail == 0, n_near, n_far, n_fail

    # Compute float min/max angles for reporting
    angles = []
    for i in range(10):
        ui = vecs[i]
        ni = math.sqrt(sum(c * c for c in ui))
        for j in range(i + 1, 10):
            vj = vecs[j]
            nj = math.sqrt(sum(c * c for c in vj))
            ct = max(-1.0, min(1.0, sum(a * b for a, b in zip(ui, vj)) / (ni * nj)))
            angles.append(math.degrees(math.acos(ct)))
    print(f"45 pairs (float): min={min(angles):.4f} deg, max={max(angles):.4f} deg")

    for label, a_lo, a_hi, b_lo in [
        ("[57, 63] U [96, 180]", Fraction(57), Fraction(63), Fraction(96)),
        ("[57.4, 62.6] U [96.4, 180]", Fraction(574, 10), Fraction(626, 10), Fraction(964, 10)),
        ("[57.5, 62.5] U [96.5, 180] (control)", Fraction(575, 10), Fraction(625, 10), Fraction(965, 10)),
    ]:
        ok, n_near, n_far, n_fail = test_window(a_lo, a_hi, b_lo)
        print(f"exact {label}: ok={ok} (near={n_near}, far={n_far}, fail={n_fail})")
    print()


def check_bstar_margins() -> None:
    print("=== 2. Exact rational geometry margins for b* ===")
    a = Fraction(948, 1000)
    b = Fraction(995, 1000)
    D = Fraction(91, 100)
    U = Fraction(1375, 1000)
    E = Fraction(150, 100)
    for z in [Fraction(1017, 1000), Fraction(10174, 10000), Fraction(1020, 1000)]:
        diff = z * z - a * a
        m_cap = Fraction(17, 19) ** 2 - (1 - (D / (2 * z)) ** 2)
        m_mix = D * D - ((b * b + z * z) / 2 - D * D / 4 + (diff / D) ** 2)
        m_diam = E * E + U * U - 4 * z * z
        print(
            f"b*={float(z):.4f}: "
            f"cap_margin={float(m_cap):+.6e} ({m_cap >= 0}), "
            f"5mix_margin={float(m_mix):+.6e} ({m_mix >= 0}), "
            f"diam_margin={float(m_diam):+.6e} ({m_diam >= 0})"
        )
    print()


# --- Standalone LP re-implementation (from mathematical specification) ---
J1 = 0.910722
J2 = 1.092018
J3 = 2.209058
CUTS = [0.91, 1.007, 1.021, 1.07, 1.32, 1.35, 1.375, 1.42, 1.44, 1.50] + [
    v / 10000.0 for v in range(10130, 10171, 5)
]


def build_pool(amin: int = 9440, bmax: int = 9950, y_vals: tuple[int, ...] = (10150, 10170),
               m_cap: int = 10, z_int: int = 200) -> list[tuple[int, int, int, int, int, int]]:
    out = []
    for m in range(9710, 9781, 10):
        for l in range(130, 221, 20):
            for u in range(140, 231, 20):
                a, b = m - l, m + u
                if a < amin or b > bmax:
                    continue
                x, y, z = (a / 1e4) ** 2, (m / 1e4) ** 2, (b / 1e4) ** 2
                lo, hi = y - x, z - y
                if not (max(lo, hi) ** 2 * 2 * 0.545 * hi <= hi * hi * 0.91 * x and (0.987**2 - y) / hi >= 0.55):
                    continue
                out.append((a, m, b, m_cap, 0, y_vals[0]))
                if a >= 9480 and 9730 <= m <= 9770:
                    for yv in y_vals:
                        out.append((a, m, b, m_cap, z_int, yv))
    return out


def eval_layers(r: np.ndarray, terms: list[tuple[int, int, int, int, int, int]],
                *, variant: str = "base") -> np.ndarray:
    if not terms:
        return np.zeros((len(r), 0), dtype=np.float64)
    arr = np.asarray(terms, dtype=np.float64)
    a_sq = (arr[:, 0] / 1e4) ** 2
    m_sq = (arr[:, 1] / 1e4) ** 2
    b_sq = (arr[:, 2] / 1e4) ** 2
    m_bound = arr[:, 3]
    z = arr[:, 4] / 1200.0
    B_rad = arr[:, 5] / 1e4
    m_rad = arr[:, 1] / 1e4
    b_rad = arr[:, 2] / 1e4
    t = r[:, None] ** 2
    eps = 1e-12

    def right_bump(x: np.ndarray) -> np.ndarray:
        return np.maximum(0.0, 1.0 - (np.maximum(x - m_sq, 0.0) / (b_sq - m_sq)) ** 2)

    def left_bump(x: np.ndarray) -> np.ndarray:
        return np.maximum(0.0, 1.0 - (np.maximum(m_sq - x, 0.0) / (m_sq - a_sq)) ** 2)

    # Primary term
    face = left_bump(t) + right_bump(t) - 1.0
    ord_c = 2.0 if variant == "ord2" else 2.5
    short_pen = 4.5 if variant == "short_half" else 9.0
    short_b = right_bump(t / J1) ** 2
    med_b = left_bump(t / J2) ** 2
    far_b = right_bump(t / J3) ** 2

    loss = np.where(
        t <= 0.91**2 + eps,
        short_pen + 0.5 * m_bound,
        np.where(
            t <= 1.32**2 + eps,
            ord_c * (short_b + med_b),
            np.where(t <= 1.42**2 + eps, 2.0, np.where(t <= 1.44**2 + eps, 1.5, far_b)),
        ),
    )
    loss += ((t >= 1.07**2 - eps) & (t <= 1.375**2 + eps)) * (14.0 - m_bound) / 2.0
    val = face - loss

    # Auxiliary term
    slope = 2.0 * 0.544639 * B_rad / (b_rad + m_rad)
    cut = (t - B_rad**2 + slope * m_rad * b_rad) / (1.0 - slope)
    aux_short = np.maximum(0.0, 1.0 - (np.maximum(cut - m_sq, 0.0) / (b_sq - m_sq)) ** 2)
    val -= np.where(t <= 0.91**2 + eps, 27.0 * z, ord_c * z * aux_short)
    val -= np.where(
        (t >= 1.021**2 - eps) & (t <= 1.32**2 + eps) & (z > 0.0),
        ord_c * (1.0 - np.maximum(0.0, 1.0 - (np.maximum(m_sq - t / J2, 0.0) / (m_sq - a_sq)) ** 2) ** 2),
        0.0,
    )
    val -= np.where((t > 1.32**2 + eps) & (t <= 1.35**2 + eps) & (z > 0.0), 0.5, 0.0)
    aux_far_b = far_b
    val -= np.where(
        (t > 1.44**2 + eps) & (t <= 1.50**2 + eps),
        z * (2.0 - aux_far_b),
        np.where((t > 1.50**2 + eps) & (t <= B_rad * B_rad * J3 + eps), z, 0.0),
    )
    val += np.where((t > 1.007**2 + eps) & (t < B_rad * B_rad - eps), z, 0.0)

    # Far-distance modifications
    if variant == "far_all_zero":
        val += np.where((t > 1.35**2 + eps) & (t <= 1.42**2 + eps), 2.0, 0.0)
        val += np.where((t > 1.42**2 + eps) & (t <= 1.44**2 + eps), 1.5, 0.0)
        val += np.where((t > 1.44**2 + eps) & (t <= 1.50**2 + eps), z * (2.0 - far_b) + far_b, 0.0)
        val += np.where((t > 1.50**2 + eps) & (t <= B_rad * B_rad * J3 + eps), z, 0.0)
    elif variant == "noI":
        val += np.where((t >= 1.07**2 - eps) & (t <= 1.375**2 + eps), 2.0, 0.0)
        val += np.where((t > 1.42**2 + eps) & (t <= 1.44**2 + eps), -0.5, 0.0)
        val += np.where((t > 1.44**2 + eps) & (t <= 1.50**2 + eps), z * (2.0 - far_b) + far_b - 2.0, 0.0)
        val += np.where(
            (t > 1.50**2 + eps) & (t <= 1.017**2 * J3 + eps),
            -2.0 + z * (t <= B_rad * B_rad * J3 + eps),
            0.0,
        )
    elif variant == "noI_w":
        far_mask = t > 1.35**2 + eps
        old_c = np.where(
            t <= 1.42**2 + eps,
            2.0,
            np.where(
                t <= 1.44**2 + eps,
                1.5,
                np.where(
                    t <= 1.50**2 + eps,
                    far_b + z * (2.0 - far_b),
                    far_b + z * (t <= B_rad * B_rad * J3 + eps),
                ),
            ),
        )
        new_c = 2.0 * np.maximum(far_b, z * (t <= B_rad * B_rad * J3 + eps))
        val += np.where((t >= 1.07**2 - eps) & (t <= 1.375**2 + eps), 2.0, 0.0)
        val += np.where(far_mask, old_c - new_c, 0.0)
    return val


def spec_matrix(k: np.ndarray, d: int = 80) -> np.ndarray:
    S = np.empty((d + 1, len(k)), dtype=np.float64)
    S[0] = -np.exp(-k)
    S[1] = S[0] * (0.5 * k - 1.0)
    for j in range(1, d):
        S[j + 1] = ((2.0 * k - 2.0 * j - 4.0) * S[j] - j * S[j - 1]) / (j + 4.0)
    return (S / np.linalg.norm(S, axis=0)).T


def space_matrix(theta: np.ndarray, terms: list, variant: str, d: int = 80, s: float = 2.0):
    t = np.cos(theta / 2.0) ** 2
    nz = (s * np.sin(theta / 2.0)) ** -6
    js = np.arange(2, d + 3, dtype=np.float64)
    U = np.sin(theta[:, None] * js) / np.sin(theta)[:, None]
    U[theta == np.pi] = ((-1.0) ** (js + 1)) * js
    norm = np.linalg.norm(U, axis=1)
    r = s * np.tan(theta / 2.0)
    A = np.zeros((len(r), d + 1 + len(terms)), dtype=np.float64)
    A[:, : d + 1] = U
    keep = r <= 1.52
    A[keep, d + 1 :] = -eval_layers(r[keep], terms, variant=variant) / np.maximum(
        2.0 * t[keep, None] ** 3, 1e-30
    )
    b = nz * (0.5 * t**3 * nz - 1.0)
    return A / norm[:, None], b / norm, norm, r, t


def solve_variant(variant: str, *, d: int = 80, s: float = 2.0, pad: float = 3e-9,
                  tol: float = 2e-10, nit: int = 12, report_dual: bool = False) -> tuple[float, float, int]:
    if variant == "m9":
        terms = build_pool(m_cap=9)
    elif variant == "m11":
        terms = build_pool(m_cap=11)
    elif variant == "z15":
        terms = build_pool(z_int=240)
    elif variant == "b0999":
        terms = build_pool(bmax=9990)
    elif variant == "Y1020":
        terms = build_pool(y_vals=(10150, 10170, 10200))
    elif variant == "a0940":
        terms = build_pool(amin=9400)
    else:
        terms = build_pool()

    k_max = 2.6 * d + 25.0
    c_obj = np.r_[np.arange(d + 1, dtype=np.float64) + 2.0, [row[3] / 2.0 for row in terms]]

    def k_grid(z: int) -> np.ndarray:
        return k_max * np.linspace(0.0, 1.0, z * d + 1) ** 2

    def th_grid(z: int) -> np.ndarray:
        sub = 8.0 / z
        return np.unique(
            np.r_[
                np.linspace(2.0 * np.arctan(0.70 / s), np.pi, z * d + 1),
                2.0
                * np.arctan(
                    np.r_[
                        CUTS,
                        np.arange(0.927, 1.036, sub * 0.00047),
                        np.arange(1.441, 1.484, sub * 0.00092),
                    ]
                    / s
                ),
            ]
        )

    k = k_grid(8)
    th = th_grid(8)
    kf = k_grid(60)
    tf = th_grid(60)

    Jk = np.pad(spec_matrix(k, d), ((0, 0), (0, len(terms))))
    Ath, bth, hth, rth, tth = space_matrix(th, terms, variant, d, s)
    A = np.vstack((Jk, Ath))
    b = np.r_[np.zeros(len(k)), bth] - pad
    # Track row metadata for dual distribution
    row_is_sp = np.r_[np.zeros(len(k), dtype=bool), np.ones(len(th), dtype=bool)]
    row_r = np.r_[np.zeros(len(k)), rth]
    row_wscale = np.r_[np.zeros(len(k)), 1.0 / (2.0 * tth**3 * hth)]

    opts = dict(threads=1, parallel=False, dual_feasibility_tolerance=tol, primal_feasibility_tolerance=tol)
    bounds = [(None, None)] * (d + 1) + [(0.0, None)] * len(terms)
    kept = None
    res = None
    err = -1.0

    for it in range(nit):
        sel = np.arange(len(b)) if kept is None else kept
        res = linprog(c_obj, A_ub=A[sel], b_ub=b[sel], bounds=bounds, method="highs-ds", options=opts)
        if kept is not None and (not res.success or (A @ res.x - b).max() > tol * 4):
            sel = np.arange(len(b))
            res = linprog(c_obj, A_ub=A[sel], b_ub=b[sel], bounds=bounds, method="highs-ds", options=opts)
        assert res.success, f"{variant} failed at iter {it}: {res.message}"
        y = res.x
        act_idx = np.flatnonzero(y[d + 1 :] > 0)
        act_terms = [terms[i] for i in act_idx]
        yz = np.r_[y[: d + 1], y[d + 1 + act_idx]]

        # Find extrema
        err = -1.0
        add_k = np.empty(0)
        add_t = np.empty(0)
        for arr, is_spec in ((kf, True), (tf, False)):
            if is_spec:
                v = spec_matrix(arr, d) @ y[: d + 1] + pad
            else:
                As, bs, _, _, _ = space_matrix(arr, act_terms, variant, d, s)
                v = As @ yz - bs + pad
            err = max(err, float(np.max(v)))
            ix = np.flatnonzero((v[1:-1] > v[:-2]) & (v[1:-1] >= v[2:]) & (v[1:-1] > -1e-4)) + 1
            if len(ix):
                lo, hi = arr[ix - 1], arr[ix + 1]
                for _ in range(18):
                    x1 = (2.0 * lo + hi) / 3.0
                    x2 = (lo + 2.0 * hi) / 3.0
                    if is_spec:
                        v1 = spec_matrix(x1, d) @ y[: d + 1] + pad
                        v2 = spec_matrix(x2, d) @ y[: d + 1] + pad
                    else:
                        A1, b1, _, _, _ = space_matrix(x1, act_terms, variant, d, s)
                        A2, b2, _, _, _ = space_matrix(x2, act_terms, variant, d, s)
                        v1 = A1 @ yz - b1 + pad
                        v2 = A2 @ yz - b2 + pad
                    lo = np.where(v1 < v2, x1, lo)
                    hi = np.where(v1 < v2, hi, x2)
                mid = 0.5 * (lo + hi)
                if is_spec:
                    vm = spec_matrix(mid, d) @ y[: d + 1] + pad
                    loc = np.r_[arr[ix], mid]
                    val = np.r_[v[ix], vm]
                    add_k = loc[val > tol * 2]
                else:
                    Am, bm, _, _, _ = space_matrix(mid, act_terms, variant, d, s)
                    vm = Am @ yz - bm + pad
                    loc = np.r_[arr[ix], mid]
                    val = np.r_[v[ix], vm]
                    add_t = loc[val > tol * 2]
                err = max(err, float(np.max(val)))
        if err <= tol * 3 or (len(add_k) + len(add_t) == 0) or it == nit - 1:
            break
        Jnew = np.pad(spec_matrix(add_k, d), ((0, 0), (0, len(terms)))) if len(add_k) else np.zeros((0, A.shape[1]))
        if len(add_t):
            At_new, bt_new, ht_new, rt_new, tt_new = space_matrix(add_t, terms, variant, d, s)
        else:
            At_new = np.zeros((0, A.shape[1]))
            bt_new = np.zeros(0)
            ht_new = rt_new = tt_new = np.zeros(0)
        slack = A @ y - b
        keep_old = np.flatnonzero(slack > -(0.0004 if it == 0 else 0.00002))
        kept = np.r_[keep_old, len(b) + np.arange(len(add_k) + len(add_t))]
        A = np.vstack((A, Jnew, At_new))
        b = np.r_[b, np.zeros(len(add_k)) - pad, bt_new - pad]
        row_is_sp = np.r_[row_is_sp, np.zeros(len(add_k), dtype=bool), np.ones(len(add_t), dtype=bool)]
        row_r = np.r_[row_r, np.zeros(len(add_k)), rt_new]
        row_wscale = np.r_[row_wscale, np.zeros(len(add_k)), 1.0 / (2.0 * tt_new**3 * ht_new)]

    n_act = int(np.sum(res.x[d + 1 :] > 0))
    if report_dual:
        margs = res.ineqlin.marginals
        sp_mask = row_is_sp[sel] & (margs < -1e-12)
        pts = sorted((float(row_r[sel][i]), float(-2.0 * margs[i] * row_wscale[sel][i])) for i in np.flatnonzero(sp_mask))
        bins = [(0, 0.95), (0.95, 0.965), (0.965, 0.98), (0.98, 1.0), (1.0, 1.02), (1.02, 1.55), (1.55, 1.65), (1.65, 2.0)]
        print("  dual ordered pairs per atom:")
        for lo, hi in bins:
            w = sum(wt for rr, wt in pts if lo <= rr < hi)
            print(f"    [{lo:.3f}, {hi:.3f}) {w:.4f}")
        v_half = 0.5 * sum(wt * (rr**-12 - 2.0 * rr**-6) for rr, wt in pts)
        print(f"  dual half-sum of V: {v_half:.6f}")
        # Verify active layers satisfy sum 2w g_j(r) ~ 10
        act_idx = np.flatnonzero(res.x[d + 1 :] > 0)
        act_terms = [terms[i] for i in act_idx]
        if act_terms and pts:
            r_pts = np.array([p[0] for p in pts])
            w_pts = np.array([p[1] for p in pts])
            G = eval_layers(r_pts, act_terms, variant=variant)
            caps = w_pts @ G
            print(f"  active layer dual sums (n={len(act_terms)}): min={caps.min():.6f}, max={caps.max():.6f}")
    return float(res.fun), err, n_act


def main() -> None:
    t0 = time.perf_counter()
    check_ten_directions()
    check_bstar_margins()

    print("=== 3. Independent LP sensitivity re-implementation (deg 80, scale 2) ===")
    variants = ["base", "far_all_zero", "noI", "noI_w", "m9", "m11", "ord2", "z15", "short_half"]
    for v in variants:
        tv = time.perf_counter()
        cost, err, nact = solve_variant(v, report_dual=(v == "base"))
        print(f"  VARIANT {v:<13s} | -E/N <= {cost:.9f} | err={err:.2e} | active={nact} | {time.perf_counter()-tv:.2f}s")

    print(f"\nALL CHECKS DONE in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
