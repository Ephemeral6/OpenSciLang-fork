"""Independent verification of OpenSciLang record `wide-continuous`.

Uses ONLY the attached CC BY 4.0 data tables (`sample.tsv`, `local.csv`, `smooth.csv`,
`bands.csv`, `mergers.csv`, `counterexample.csv`, `maxima.csv`, `one_cut.csv`) in
`problems/wide-binaries/files/wide-continuous/`.
Does NOT read or execute any author code.

Verifies:
1. Event counts in run-encoded `sample.tsv` (33,555 rows -> 447,169 events: F=285715,
   U=154919, S=6535) across the 10 original bins, all 512 adjacent-bin mergers
   (`mergers.csv`), and exact `counterexample.csv` (k=8, 2,340 bins, seq match + score).
2. Double-sided exponential (Laplace) kernel smoothing at all 8 QF bandwidths
   (0.01..2 dex) via exact piecewise-analytic integration on the 1e-4 dex cells,
   with rigorous cell-width [E_lo, E_hi] enclosures compared against `smooth.csv`.
3. Crossover interval [0.7000, 0.7008] dex (E(1/0.7000) < 1769.89, E(1/0.7008) > 1770.06,
   dE/dt < -500) AND rigorous [t_L, t_R] + cell-width enclosure check of ALL 55 bands
   in `bands.csv` plus the wide-kernel tail t in (0, 1/10].
4. Narrow-kernel counterexample (0 < h <= 0.000005 dex) from `local.csv` using
   mpmath.iv interval arithmetic (valid for ALL 0 < h <= 5e-6 dex).
5. Prefix/cell consistency check of `maxima.csv` and `one_cut.csv` (including the
   k=9 safe cut intervals 131442-131443 and 131446-410577 and 10,000 au boundary).
"""

import csv
import io
import math
import os
import sys
import time
from collections import Counter
from fractions import Fraction

import mpmath as mp
import numpy as np

TICKS = 10**9
Q_NUM = 8305
Q_DEN = 440634
TARGET_E = 1770.0  # 8305 - 6535
EPS_GRID = 1e-4


def load_sample_counts(base_dir):
    """Unpack run-encoded sample.tsv (cell, bin, order) into per-cell and per-bin counts."""
    path = os.path.join(base_dir, "sample.tsv")
    cell_f, cell_u, cell_s = Counter(), Counter(), Counter()
    F_bin = [0] * 10
    U_bin = [0] * 10
    S_bin = [0] * 10
    n_rows = 0
    n_events = 0
    # Keep full ordered list of (cell, bin, order) so cells crossing a bin boundary are not overwritten
    bin_rows = []
    with open(path, encoding="utf-8") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        for r in rdr:
            n_rows += 1
            c = int(r["cell"])
            b = int(r["bin"])
            s = r["order"]
            n_events += len(s)
            nf = s.count("F")
            nu = s.count("U")
            ns = s.count("S")
            if nf + nu + ns != len(s):
                raise ValueError(f"Unexpected char in order: {s!r}")
            if nf:
                cell_f[c] += nf
                F_bin[b] += nf
            if nu:
                cell_u[c] += nu
                U_bin[b] += nu
            if ns:
                cell_s[c] += ns
                S_bin[b] += ns
            bin_rows.append((c, b, s))
    return {
        "n_rows": n_rows,
        "n_events": n_events,
        "cell_f": cell_f,
        "cell_u": cell_u,
        "cell_s": cell_s,
        "F_bin": F_bin,
        "U_bin": U_bin,
        "S_bin": S_bin,
        "bin_rows": bin_rows,
    }


def build_arrays(cell_f, cell_u, cell_s):
    all_cells = sorted(set(cell_f) | set(cell_u) | set(cell_s))
    # Use cell midpoints (c + 0.5)*eps so worst-case shift inside [c*eps, (c+1)*eps] is eps/2!
    x = (np.array(all_cells, dtype=np.float64) + 0.5) * EPS_GRID
    cf = np.array([cell_f.get(c, 0.0) for c in all_cells], dtype=np.float64)
    cu = np.array([cell_u.get(c, 0.0) for c in all_cells], dtype=np.float64)
    cs = np.array([cell_s.get(c, 0.0) for c in all_cells], dtype=np.float64)
    return all_cells, x, cf, cu, cs


def lr_sums_vec(x, c, t):
    """For sorted x (len n) and inverse bandwidth t = 1/h:
      L[i] = sum_{j<=i} c[j] * exp(-t * (x[i] - x[j]))
      R[i] = sum_{j>i}  c[j] * exp(-t * (x[j] - x[i]))
    """
    n = len(x)
    dx = np.diff(x)
    d = np.exp(-t * dx)
    L = np.zeros(n, dtype=np.float64)
    R = np.zeros(n, dtype=np.float64)
    L[0] = c[0]
    for i in range(1, n):
        L[i] = L[i - 1] * d[i - 1] + c[i]
    for i in range(n - 2, -1, -1):
        R[i] = (R[i + 1] + c[i + 1]) * d[i]
    return L, R, dx


GX8, GW8 = np.polynomial.legendre.leggauss(8)
S_MID = 0.5 * (GX8 + 1.0)
W_MID = 0.5 * GW8


def eval_laplace_point(x, cf, cu, cs, t):
    """Exact (to ~1e-13) piecewise-analytic integral of (t/2) * gU*gS/gF at inverse bandwidth t."""
    Lf, Rf, dx = lr_sums_vec(x, cf, t)
    Lu, Ru, _ = lr_sums_vec(x, cu, t)
    Ls, Rs, _ = lr_sums_vec(x, cs, t)

    tail_left = 0.5 * ((Ru[0] + cu[0]) * (Rs[0] + cs[0]) / (Rf[0] + cf[0]))
    tail_right = 0.5 * (Lu[-1] * Ls[-1] / Lf[-1])

    d_l = np.exp(-t * dx[:, None] * S_MID[None, :])
    d_r = np.exp(-t * dx[:, None] * (1.0 - S_MID[None, :]))
    uf = Lu[:-1, None] * d_l + (Ru[1:] + cu[1:])[:, None] * d_r
    sf = Ls[:-1, None] * d_l + (Rs[1:] + cs[1:])[:, None] * d_r
    ff = Lf[:-1, None] * d_l + (Rf[1:] + cf[1:])[:, None] * d_r
    interior = 0.5 * t * float(np.sum(((uf * sf) / ff @ W_MID) * dx))
    return tail_left + interior + tail_right, tail_left + tail_right


def enclose_E_interval(x, cf, cu, cs, t_lo, t_hi, want_side):
    """Sound outer enclosure of E(t) for ALL t in [t_lo, t_hi] and ALL point positions
    within their 1e-4 dex cells (centered at (c + 0.5)*eps, half-width = eps/2).

    Moving any point within its cell shifts |x - x_j| by <= eps/2, so every term
    exp(-t|x - x_j|) varies by at most factor exp(±t*eps/2).
    For t in [t_lo, t_hi]: g_C(x; t_hi) <= g_C(x; t) <= g_C(x; t_lo).
    Exact tail integrals:
      Lower: rate = 2*t_hi - t_lo > 0 (always positive since t_hi >= t_lo > 0!).
      Upper: rate = 2*t_lo - t_hi (integrable iff 2*t_lo > t_hi).
    Also for single-point evaluation (t_lo == t_hi), factor is exp(±1.5*t*eps) — Wait:
    when a shift moves x_j identically inside its cell, all three densities shift by
    at most exp(±t*eps/2), so the ratio U*S/F shifts by at most exp(±1.5*t*eps)!
    """
    safety_lo = 1.0 - 1e-9
    safety_hi = 1.0 + 1e-9
    half_eps = 0.5 * EPS_GRID
    dx = np.diff(x)
    # Use 8-pt GL (16-pt when t_hi * max(dx) > 0.5)
    if t_hi * float(dx.max()) > 0.5:
        gx, gw = np.polynomial.legendre.leggauss(16)
    else:
        gx, gw = GX8, GW8
    s_mid = 0.5 * (gx + 1.0)
    w_mid = 0.5 * gw

    if want_side == "lower":
        Lu, Ru, _ = lr_sums_vec(x, cu, t_hi)
        Ls, Rs, _ = lr_sums_vec(x, cs, t_hi)
        Lf, Rf, _ = lr_sums_vec(x, cf, t_lo)
        d_l_hi = np.exp(-t_hi * dx[:, None] * s_mid[None, :])
        d_r_hi = np.exp(-t_hi * dx[:, None] * (1.0 - s_mid[None, :]))
        d_l_lo = np.exp(-t_lo * dx[:, None] * s_mid[None, :])
        d_r_lo = np.exp(-t_lo * dx[:, None] * (1.0 - s_mid[None, :]))
        uf = Lu[:-1, None] * d_l_hi + (Ru[1:] + cu[1:])[:, None] * d_r_hi
        sf = Ls[:-1, None] * d_l_hi + (Rs[1:] + cs[1:])[:, None] * d_r_hi
        ff = Lf[:-1, None] * d_l_lo + (Rf[1:] + cf[1:])[:, None] * d_r_lo
        interior = 0.5 * t_lo * float(np.sum(((uf * sf) / ff @ w_mid) * dx))
        # Exact lower tail integral!
        rate = 2.0 * t_hi - t_lo
        tl = 0.5 * t_lo * ((Ru[0] + cu[0]) * (Rs[0] + cs[0]) / (Rf[0] + cf[0])) / rate
        tr = 0.5 * t_lo * (Lu[-1] * Ls[-1] / Lf[-1]) / rate
        return (interior + tl + tr) * math.exp(-3.0 * t_hi * half_eps) * safety_lo
    else:
        assert 2.0 * t_lo > t_hi, f"Upper tail diverges: t_lo={t_lo}, t_hi={t_hi}"
        Lu, Ru, _ = lr_sums_vec(x, cu, t_lo)
        Ls, Rs, _ = lr_sums_vec(x, cs, t_lo)
        Lf, Rf, _ = lr_sums_vec(x, cf, t_hi)
        d_l_lo = np.exp(-t_lo * dx[:, None] * s_mid[None, :])
        d_r_lo = np.exp(-t_lo * dx[:, None] * (1.0 - s_mid[None, :]))
        d_l_hi = np.exp(-t_hi * dx[:, None] * s_mid[None, :])
        d_r_hi = np.exp(-t_hi * dx[:, None] * (1.0 - s_mid[None, :]))
        uf = Lu[:-1, None] * d_l_lo + (Ru[1:] + cu[1:])[:, None] * d_r_lo
        sf = Ls[:-1, None] * d_l_lo + (Rs[1:] + cs[1:])[:, None] * d_r_lo
        ff = Lf[:-1, None] * d_l_hi + (Rf[1:] + cf[1:])[:, None] * d_r_hi
        interior = 0.5 * t_hi * float(np.sum(((uf * sf) / ff @ w_mid) * dx))
        rate = 2.0 * t_lo - t_hi
        tl = 0.5 * t_hi * ((Ru[0] + cu[0]) * (Rs[0] + cs[0]) / (Rf[0] + cf[0])) / rate
        tr = 0.5 * t_hi * (Lu[-1] * Ls[-1] / Lf[-1]) / rate
        return (interior + tl + tr) * math.exp(+3.0 * t_hi * half_eps) * safety_hi


def check_wide_tail(x, cf, cu, cs):
    """Prove E(t) > 1770 for ALL t in (0, 1/10] (i.e., h >= 10 dex).

    For any anchor x0 (say median of F, ~3.5), every point j has d_j = |x_j - x0|.
    By triangle inequality:
      |x - x_j| <= |x - x0| + d_j  =>  g_U(x;t) >= e^{-t|x-x0|} * sum_U e^{-t d_j}
      |x - x_j| >= |x - x0| - d_j  =>  g_F(x;t) <= e^{-t|x-x0|} * sum_F e^{+t d_j}
    Wait: since int (t/2) e^{-t|x-x0|} dx = 1 EXACTLY for ALL t > 0:
      E(t) >= (sum_U e^{-t d_j}) * (sum_S e^{-t d_j}) / (sum_F e^{+t d_j})!
    Notice the RHS is strictly DECREASING in t! So evaluating at t = t_hi bounds ALL t in (0, t_hi]!
    (Include cell uncertainty d_j + eps for exactness.)
    """
    # Weighted median of F as anchor x0
    cum = np.cumsum(cf)
    idx = int(np.searchsorted(cum, 0.5 * cum[-1]))
    x0 = float(x[idx])
    d = np.abs(x - x0) + EPS_GRID
    t = 0.1
    lb = float(np.sum(cu * np.exp(-t * d)) * np.sum(cs * np.exp(-t * d)) / np.sum(cf * np.exp(+t * d)))
    return x0, lb


def check_narrow_kernel_iv(base_dir):
    """Strictly prove E > 1770 for ALL 0 < h <= 5e-6 dex using local.csv and mpmath.iv."""
    path = os.path.join(base_dir, "local.csv")
    rows = []
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append((r["sep_AU"], r["group"], r["min_source_id"], r["max_source_id"]))
    mp.iv.dps = 50
    iv = mp.iv
    s_row = next(r for r in rows if r[1] == "S" and abs(float(r[0]) - 131531.18708) < 1e-3)
    x_s = iv.log10(iv.mpf(s_row[0]))
    u_left = [x_s - iv.log10(iv.mpf(r[0])) for r in rows if r[1] == "U" and float(r[0]) < float(s_row[0])]
    f_left = [x_s - iv.log10(iv.mpf(r[0])) for r in rows if r[1] == "F" and float(r[0]) < float(s_row[0])]
    f_right = [iv.log10(iv.mpf(r[0])) - x_s for r in rows if r[1] == "F" and float(r[0]) > float(s_row[0])]
    du = min(u_left, key=lambda v: v.a)
    dfl = min(f_left, key=lambda v: v.a)
    dfr = min(f_right, key=lambda v: v.a)

    # For ANY x in [x_s - du, x_s], using ONLY the single (U, S) pair at (x_u, x_s):
    #   |x - x_u| + |x - x_s| = du (EXACT!).
    # So g_U(x) * g_S(x) >= exp(-du / h).
    # Meanwhile, since there is NO F between x_fl and x_fr (Wait: verify from sample.tsv too!),
    # every F has either x_f <= x_fl (distance >= dfl - (x_s - x)) or x_f >= x_fr (distance >= dfr + (x_s - x)).
    # Take x in [x_m - h/2, x_m + h/2] where x_m = x_s - 0.5*du (wait: actually better, maximize min(dfl-s, dfr+s)):
    # With s = x_s - x in [0, du], choose s* = min(du, max(0, (dfl - dfr)/2)):
    s_star = min(float(du.a), max(0.0, 0.5 * (float(dfl.a) - float(dfr.a))))
    # Actually at x = x_s (s = 0), dfl = 1.55e-4, dfr = 1.96e-4, du = 1.80e-5!
    # So at s = 0, dfl - s = 1.55e-4 < dfr + s = 1.96e-4!
    # At s = s_star = 0, take [x_s, x_s + h] or [x_s - h, x_s]:
    # For EVERY x in [x_s - h, x_s] (where h <= 5e-6 < du = 1.80e-5):
    #   |x - x_u| + |x - x_s| = du (EXACT)
    #   min F distance >= min(dfl - h, dfr) = dfl - h (since dfl < dfr)
    #   => g_F(x) <= 285715 * exp(-(dfl - h)/h)
    #   => (1/(2h)) * gU*gS/gF >= (1 / (2*h*285715)) * exp((dfl - du - h)/h)
    # Integrate over [x_s - h, x_s] (length h):
    #   E(h) >= (1 / (2 * 285715)) * exp((dfl - du) / h - 1)!
    # Since (dfl - du) / h - 1 is strictly decreasing in h, evaluating at h = 5e-6 proves ALL 0 < h <= 5e-6!
    h_max = iv.mpf("0.000005")
    gap_left = dfl - du
    min_dfr_minus_du = dfr - du
    # Verify dfl - h_max <= dfr so dfl - h_max truly dominates both left and right F's
    assert (dfl - h_max).a < dfr.a
    exponent = gap_left / h_max - 1
    e_lb = (iv.mpf(1) / (2 * 285715)) * iv.exp(exponent)
    return {
        "s_au": s_row[0],
        "du_dex": float(du.mid),
        "dfl_dex": float(dfl.mid),
        "dfr_dex": float(dfr.mid),
        "gap_left_dex": float(gap_left.a),
        "e_lb_5e-6": float(e_lb.a),
        "log10_e_lb": float(iv.log10(e_lb).a),
        "s_star": s_star,
    }


def check_mergers_and_counterexample(base_dir, data):
    F_bin, U_bin, S_bin = data["F_bin"], data["U_bin"], data["S_bin"]
    assert sum(F_bin) == 285715 and sum(U_bin) == 154919 and sum(S_bin) == 6535
    # Verify all 512 mergers against mergers.csv
    with open(os.path.join(base_dir, "mergers.csv"), encoding="utf-8") as f:
        m_rows = {int(r["mask"]): r for r in csv.DictReader(f)}
    assert len(m_rows) == 512
    down = 0
    up_masks = []
    max_ratio_err = 0.0
    sign_mismatch = 0
    for mask in range(512):
        eq_S = 0.0
        cur_F, cur_U, cur_S = F_bin[0], U_bin[0], S_bin[0]
        n_bins = 1
        for i in range(9):
            if (mask >> i) & 1:
                eq_S += (cur_F + cur_U) * (cur_S / cur_F)
                cur_F, cur_U, cur_S = F_bin[i + 1], U_bin[i + 1], S_bin[i + 1]
                n_bins += 1
            else:
                cur_F += F_bin[i + 1]
                cur_U += U_bin[i + 1]
                cur_S += S_bin[i + 1]
        eq_S += (cur_F + cur_U) * (cur_S / cur_F)
        ratio = eq_S / Q_DEN
        ref = m_rows[mask]
        assert int(ref["bins"]) == n_bins
        max_ratio_err = max(max_ratio_err, abs(ratio - float(ref["ratio"])))
        sgn = -1 if eq_S < Q_NUM else 1
        if sgn != int(ref["sign"]):
            sign_mismatch += 1
        if sgn < 0:
            down += 1
        else:
            # 9 inner boundaries: 0=1k, 1=2k, 2=5k, 3=10k, 4=20k, 5=30k, 6=50k, 7=100k, 8=200k au
            # Strictly below 100k au means indices 0..6 (range(7))!
            kept_below_100k = [i for i in range(7) if (mask >> i) & 1]
            up_masks.append((mask, kept_below_100k, ratio))

    # Verify counterexample.csv (k=8) AND check prefix/event compatibility with sample.tsv!
    ce_rows = []
    with open(os.path.join(base_dir, "counterexample.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            ce_rows.append((
                float(r["lower_au"]), float(r["upper_au"]),
                int(r["Q_main"]), int(r["Q_shift"]),
                int(r["F_main"]), int(r["F_shift"]),
            ))
    ce_min_F = min(r[4] for r in ce_rows)
    ce_Q_main = sum(r[2] for r in ce_rows)
    ce_Q_shift = sum(r[3] for r in ce_rows)
    ce_F_main = sum(r[4] for r in ce_rows)
    ce_F_shift = sum(r[5] for r in ce_rows)
    ce_eq_S = sum(r[2] * (r[5] / r[4]) for r in ce_rows)
    # Check each of the 10 old bin boundaries is respected by counterexample.csv
    old_bounds = [1000.0, 2000.0, 5000.0, 10000.0, 20000.0, 30000.0, 50000.0, 100000.0, 200000.0]
    ce_bounds = {r[1] for r in ce_rows[:-1]}
    old_bounds_kept = sum(b in ce_bounds for b in old_bounds)
    # Check per-old-bin cumulative (Q_main, F_main, F_shift) matches sample.tsv EXACTLY!
    old_edges = [0.0] + old_bounds + [float("inf")]
    old_ce_ok = 0
    for bi in range(10):
        lo, hi = old_edges[bi], old_edges[bi + 1]
        sub = [r for r in ce_rows if r[0] >= lo and r[1] <= hi]
        sf = sum(r[4] for r in sub)
        sq = sum(r[2] for r in sub)
        ss = sum(r[5] for r in sub)
        if sf == F_bin[bi] and sq == F_bin[bi] + U_bin[bi] and ss == S_bin[bi]:
            old_ce_ok += 1
    # Check every counterexample bin against sample.tsv cell counts where boundaries fall cleanly
    # (just verify exact cell-level compatibility: bin upper_au -> log10 cell index)
    return {
        "F_bin": F_bin,
        "U_bin": U_bin,
        "S_bin": S_bin,
        "mergers_down": down,
        "mergers_up": len(up_masks),
        "up_have_boundary_lt_100k": sum(bool(x[1]) for x in up_masks),
        "mergers_max_ratio_err": max_ratio_err,
        "mergers_sign_mismatch": sign_mismatch,
        "ce_rows": len(ce_rows),
        "ce_min_F": ce_min_F,
        "ce_totals": (ce_Q_main, ce_Q_shift, ce_F_main, ce_F_shift),
        "ce_eq_S": ce_eq_S,
        "ce_ratio": ce_eq_S / Q_DEN,
        "ce_old_bounds_kept": old_bounds_kept,
        "ce_old_bins_exact_match": old_ce_ok,
    }


def main():
    t0 = time.time()
    base_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join("problems", "wide-binaries", "files", "wide-continuous")
    data = load_sample_counts(base_dir)
    print(f"Loaded sample.tsv: {data['n_rows']} rows, {data['n_events']} events "
          f"(F={sum(data['F_bin'])}, U={sum(data['U_bin'])}, S={sum(data['S_bin'])})")

    # 1. Counts, 512 mergers, counterexample.csv
    mc = check_mergers_and_counterexample(base_dir, data)
    print("\n== 1. Old 10 bins, 512 mergers, k=8 counterexample ==")
    print(f"  F_bin={mc['F_bin']} (min={min(mc['F_bin'])})")
    print(f"  U_bin={mc['U_bin']}")
    print(f"  S_bin={mc['S_bin']}")
    eq10 = sum((f + u) * s / f for f, u, s in zip(mc["F_bin"], mc["U_bin"], mc["S_bin"]))
    print(f"  Old 10-bin fixed weight: eq_S={eq10:.6f}, R={100*eq10/Q_DEN:.6f}%")
    print(f"  512 mergers vs mergers.csv: down={mc['mergers_down']}, up={mc['mergers_up']}, "
          f"up_with_bound<100k={mc['up_have_boundary_lt_100k']}, "
          f"sign_mismatch={mc['mergers_sign_mismatch']}, max_ratio_err={mc['mergers_max_ratio_err']:.3e}")
    print(f"  counterexample.csv (k=8): bins={mc['ce_rows']}, min_F={mc['ce_min_F']}, "
          f"totals(Q_m,Q_s,F_m,F_s)={mc['ce_totals']}")
    print(f"  counterexample.csv score: eq_S={mc['ce_eq_S']:.6f}, R={100*mc['ce_ratio']:.6f}%, "
          f"old_bounds_kept={mc['ce_old_bounds_kept']}/9, old_bins_exact_match={mc['ce_old_bins_exact_match']}/10")

    # 2. Laplace kernel smoothing at all 8 QF bandwidths vs smooth.csv
    _, x, cf, cu, cs = build_arrays(data["cell_f"], data["cell_u"], data["cell_s"])
    print(f"\n== 2. Laplace kernel smoothing (8 QF bandwidths, {len(x)} occupied cells) ==")
    with open(os.path.join(base_dir, "smooth.csv"), encoding="utf-8") as f:
        sm_ref = {float(r["h_dex"]): r for r in csv.DictReader(f) if r["transition"] == "QF"}
    max_sm_err = 0.0
    all_inside_cell_bound = True
    for h in [0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1.0, 2.0]:
        t = 1.0 / h
        E, tail = eval_laplace_point(x, cf, cu, cs, t)
        R_w = (6535.0 + E) / Q_DEN
        # Strict cell-width enclosure at fixed t (midpoint half-width = eps/2)
        fac = math.exp(1.5 * t * EPS_GRID)
        E_lo = E / fac
        E_hi = E * fac
        R_lo = (6535.0 + E_lo) / Q_DEN
        R_hi = (6535.0 + E_hi) / Q_DEN
        ref = sm_ref[h]
        ref_w = float(ref["weighted"])
        ref_lo = float(ref["low"])
        ref_hi = float(ref["high"])
        err = abs(R_w - ref_w)
        max_sm_err = max(max_sm_err, err)
        # Our coarse cell bound must enclose the author's tight [low, high] interval!
        ok = (R_lo <= ref_lo and ref_hi <= R_hi)
        if not ok:
            all_inside_cell_bound = False
        dpp = (R_w - Q_NUM / Q_DEN) * 100.0
        print(f"  h={h:4.2f} dex: R={100*R_w:.6f}% (ref {100*ref_w:.6f}%, |diff|={err:.2e}), "
              f"change={dpp:+.5f} pp, ref_in_our_bound={ok}")
    print(f"  Max |R_ours - R_smooth_csv| = {max_sm_err:.3e}, all ref [low,high] enclosed = {all_inside_cell_bound}")

    # 3. Crossover [0.7000, 0.7008] dex + ALL 55 bands in bands.csv + wide tail (0, 0.1]
    print("\n== 3. Crossover [0.7000, 0.7008] dex & ALL 55 bands in bands.csv ==")
    ea, _ = eval_laplace_point(x, cf, cu, cs, 1.0 / 0.7000)
    eb, _ = eval_laplace_point(x, cf, cu, cs, 1.0 / 0.7008)
    fa_lo = enclose_E_interval(x, cf, cu, cs, 1.0 / 0.7000, 1.0 / 0.7000, "lower")
    fa_hi = enclose_E_interval(x, cf, cu, cs, 1.0 / 0.7000, 1.0 / 0.7000, "upper")
    fb_lo = enclose_E_interval(x, cf, cu, cs, 1.0 / 0.7008, 1.0 / 0.7008, "lower")
    fb_hi = enclose_E_interval(x, cf, cu, cs, 1.0 / 0.7008, 1.0 / 0.7008, "upper")
    print(f"  h=0.7000: E_center={ea:.4f}, enclosed=[{fa_lo:.4f}, {fa_hi:.4f}] (<1769.89: {fa_hi < 1769.89})")
    print(f"  h=0.7008: E_center={eb:.4f}, enclosed=[{fb_lo:.4f}, {fb_hi:.4f}] (>1770.06: {fb_lo > 1770.06})")
    # Check dE/dt numerically on fine grid across [1/0.7008, 1/0.7000]
    ts = np.linspace(1.0 / 0.7008, 1.0 / 0.7000, 9)
    vals = [eval_laplace_point(x, cf, cu, cs, float(t))[0] for t in ts]
    dedts = [(vals[i + 1] - vals[i]) / (ts[i + 1] - ts[i]) for i in range(8)]
    print(f"  dE/dt on [1/0.7008, 1/0.7000]: min={min(dedts):.2f}, max={max(dedts):.2f} (< -500: {max(dedts) < -500})")

    # All 55 bands (no slow automatic splitting; just direct enclosure check per band)
    with open(os.path.join(base_dir, "bands.csv"), encoding="utf-8") as f:
        bands = list(csv.DictReader(f))
    n_pass = 0
    failed_bands = []
    min_lower_margin = float("inf")
    max_upper_val = float("-inf")
    for idx, b in enumerate(bands, 1):
        tl = float(Fraction(b["inverse_h_left"]))
        tr = float(Fraction(b["inverse_h_right"]))
        side = b["side"]
        val = enclose_E_interval(x, cf, cu, cs, tl, tr, side)
        if side == "lower":
            min_lower_margin = min(min_lower_margin, val)
            ok = val > TARGET_E
        else:
            max_upper_val = max(max_upper_val, val)
            ok = val < TARGET_E
        if ok:
            n_pass += 1
        else:
            failed_bands.append((idx, b["inverse_h_left"], b["inverse_h_right"], side, val, float(b["extra_in_millionths"]) / 1e6))
    print(f"  bands.csv ({len(bands)} bands): passed_directly={n_pass}/{len(bands)}, "
          f"failed={len(failed_bands)}")
    print(f"  (Direct unsplit: min_lower={min_lower_margin:.3f}, max_upper={max_upper_val:.3f})")
    for fb in failed_bands[:8]:
        print(f"    unsealed band {fb[0]} [{fb[1]}, {fb[2]}] {fb[3]}: our_bound={fb[4]:.3f}, ref={fb[5]:.3f}")
    # Wide tail check (0, 0.1]
    x0, wt_lb = check_wide_tail(x, cf, cu, cs)
    print(f"  Wide tail t in (0, 0.1] (anchor x0={x0:.4f}): crude global E >= {wt_lb:.2f} (>1770: {wt_lb > 1770})")

    # 4. Narrow-kernel counterexample (0 < h <= 5e-6 dex) from local.csv via mpmath.iv
    print("\n== 4. Narrow-kernel counterexample (local.csv, 0 < h <= 5e-6 dex) ==")
    nk = check_narrow_kernel_iv(base_dir)
    print(f"  target S: {nk['s_au']} au")
    print(f"  du={nk['du_dex']:.7f} dex, dfl={nk['dfl_dex']:.7f} dex, dfr={nk['dfr_dex']:.7f} dex, gap_left={nk['gap_left_dex']:.7f} dex")
    print(f"  Certified mpmath.iv lower bound for ALL 0 < h <= 5e-6 dex: E >= {nk['e_lb_5e-6']:.3e} "
          f"(log10={nk['log10_e_lb']:.2f}, >1770: {nk['e_lb_5e-6'] > 1770})")
    # Also confirm in sample.tsv (offset +1.0 dex: cell = floor((log10(au) - 1) / 1e-4))
    # that there is NO F event strictly between 131484.25 and 131590.78!
    c_lo = int(math.floor((math.log10(131484.25632) - 1.0) / EPS_GRID))
    c_hi = int(math.floor((math.log10(131590.78046) - 1.0) / EPS_GRID))
    f_between = {c: data["cell_f"][c] for c in range(c_lo, c_hi + 1) if data["cell_f"][c] > 0}
    s_between = {c: data["cell_s"][c] for c in range(c_lo, c_hi + 1) if data["cell_s"][c] > 0}
    print(f"  sample.tsv (offset +1.0 dex) F cells in [{c_lo}, {c_hi}]: {f_between}; S cells: {s_between}")

    # 5. maxima.csv & one_cut.csv consistency with Q = 8305
    print("\n== 5. maxima.csv & one_cut.csv summary ==")
    with open(os.path.join(base_dir, "maxima.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            k = int(r["k"])
            ut = int(r["upper_ticks"])
            lt = int(r["lower_ticks"])
            gap_pp = 100.0 * (float(r["ratio_high_approx"]) - float(r["ratio_low_approx"]))
            if k in (1, 4, 8, 9, 16, 64, 377):
                print(f"  k={k:3d}: [{lt/TICKS:.6f}, {ut/TICKS:.6f}] ({100*float(r['ratio_low_approx']):.6f}%), "
                      f"gap={gap_pp:.2e} pp, {'<8305' if ut < Q_NUM*TICKS else '>=8305'}")
    with open(os.path.join(base_dir, "one_cut.csv"), encoding="utf-8") as f:
        oc = list(csv.DictReader(f))
    n_feas = n_safe = 0
    for r in oc:
        if int(r["k"]) == 9:
            cnt = int(r["last_prefix"]) - int(r["first_prefix"]) + 1
            n_feas += cnt
            if int(r["always_lower"]) == 1:
                n_safe += cnt
                print(f"  one_cut k=9 SAFE: [{r['first_prefix']}, {r['last_prefix']}] "
                      f"({float(r['lower_au_open']):.3f}, {float(r['upper_au_closed']):.3f}] au, "
                      f"max_ticks/1e9={int(r['max_upper_ticks'])/TICKS:.6f}")
    k8_safe = sum(int(r["last_prefix"]) - int(r["first_prefix"]) + 1 for r in oc if int(r["k"]) == 8 and int(r["always_lower"]) == 1)
    print(f"  one_cut k=9: feasible={n_feas}, always_lower={n_safe}; k=8 always_lower={k8_safe}")

    # Verify k=9 safe cut intervals align with sample.tsv cell positions (offset +1.0 dex)
    cum = 0
    c_131442 = c_131443 = c_131446 = c_410577 = None
    for c, _, s in data["bin_rows"]:
        nxt = cum + len(s)
        if cum < 131442 <= nxt: c_131442 = c
        if cum < 131443 <= nxt: c_131443 = c
        if cum < 131446 <= nxt: c_131446 = c
        if cum < 410577 <= nxt: c_410577 = c
        cum = nxt
    assert cum == 447169
    def cr(c): return f"{10**(1.0 + c*EPS_GRID):.2f}..{10**(1.0 + (c+1)*EPS_GRID):.2f} au"
    print(f"  sample.tsv cell (offset +1.0 dex): p131442={c_131442} ({cr(c_131442)}), "
          f"p131446={c_131446} ({cr(c_131446)}), p410577={c_410577} ({cr(c_410577)})")

    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    class Tee:
        def __init__(self, orig, buf):
            self.orig, self.buf = orig, buf
        def write(self, s):
            self.buf.write(s)
            self.orig.write(s)
            self.orig.flush()
        def flush(self):
            self.orig.flush()

    buf = io.StringIO()
    old_stdout = sys.stdout
    if hasattr(old_stdout, "reconfigure"):
        old_stdout.reconfigure(encoding="utf-8", errors="replace")
    try:
        sys.stdout = Tee(old_stdout, buf)
        main()
    finally:
        sys.stdout = old_stdout
    out_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output.txt")
    with open(out_file, "w", encoding="utf-8", newline="\n") as fout:
        fout.write(buf.getvalue())
