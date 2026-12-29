"""Independent verification of 20261226-154525-gavinnull-9cb4
(Hamlington et al. 2024, Commun. Earth Environ. 5:601, doi:10.1038/s43247-024-01761-5).

Usage:
    python gmsl_indep_verify.py <dir_with_4_zenodo_txt_files>
"""
import os
import sys
import numpy as np


def load_zenodo(path):
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("HDR") or s.startswith("#"):
                continue
            parts = s.split()
            try:
                vals = [float(x) for x in parts]
            except ValueError:
                continue
            if len(vals) >= 2 and vals[1] < 90000:  # exclude 99900 extrapolation fill values
                rows.append(vals[:4] if len(vals) >= 4 else vals + [np.nan] * (4 - len(vals)))
    arr = np.array(rows, dtype=float)
    return arr[:, 0], arr[:, 1] * 10.0, arr[:, 2] * 10.0  # convert cm -> mm


def fit_quad(t, y, t_ref=2008.5, seasonal=False):
    dt = t - t_ref
    cols = [0.5 * dt ** 2, dt, np.ones_like(dt)]
    if seasonal:
        w = 2.0 * np.pi
        cols += [np.cos(w * t), np.sin(w * t), np.cos(2 * w * t), np.sin(2 * w * t)]
    X = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    a, b, c = beta[0], beta[1], beta[2]
    yhat = X[:, :3] @ beta[:3]
    return a, b, c, yhat


def internal_checks():
    print("=== A. INTERNAL CONSISTENCY (PAPER NUMBERS ONLY) ===")
    # Grid scan rounding bounds: b in [3.25, 3.35], a in [0.075, 0.085]
    bs = np.linspace(3.25, 3.35, 401)
    as_ = np.linspace(0.075, 0.085, 401)
    B, A = np.meshgrid(bs, as_)
    r = lambda t: B + A * (t - 2008.5)
    # 2008.5 -> 2050.0 rise:
    rise_085_50 = 0.5 * A * (2050.0 - 2008.5) ** 2 + B * (2050.0 - 2008.5)
    mask = (
        (np.abs(r(1993.0) - 2.1) <= 0.05)
        & (np.abs(r(2024.0) - 4.5) <= 0.05)
        & (np.abs(r(2030.0) - 5.0) <= 0.05)
        & (np.abs(r(2040.0) - 5.8) <= 0.05)
        & (np.abs(r(2050.0) - 6.5) <= 0.05)
        & (np.abs(rise_085_50 - 205.0) <= 0.5)
    )
    print(f"Feasible grid fraction (rounding): {mask.sum()}/{mask.size} ({100*mask.mean():.2f}%)")
    if mask.any():
        print(f"  b range: [{B[mask].min():.4f}, {B[mask].max():.4f}] mm/yr")
        print(f"  a range: [{A[mask].min():.4f}, {A[mask].max():.4f}] mm/yr^2")
        r20_50 = 15.0 * (r(2030.0) + r(2040.0))
        r24_54 = 30.0 * r(2039.0)
        print(f"  2020-2050 rise in feasible set: [{r20_50[mask].min():.2f}, {r20_50[mask].max():.2f}] mm (Table 1: 169)")
        print(f"  2024-2054 rise in feasible set: [{r24_54[mask].min():.2f}, {r24_54[mask].max():.2f}] mm")

    # Fig. 1 inset exact 3-decimal acceleration a = 0.077
    a_fig1 = 0.077
    b_fig1 = 3.3
    print(f"Fig. 1 inset (b=3.3, a=0.077):")
    print(f"  r(1992.0)={b_fig1 + a_fig1*(1992.0-2008.5):.3f}, r(1993.0)={b_fig1 + a_fig1*(1993.0-2008.5):.3f}, r(2024.0)={b_fig1 + a_fig1*(2024.0-2008.5):.3f}")
    print(f"  2020-2050 rise (b=3.3, a=0.077) = {30.0*(b_fig1 + a_fig1*(2035.0-2008.5)):.2f} mm")
    print(f"  2020-2050 rise (b=3.349, a=0.077) = {30.0*(3.349 + a_fig1*(2035.0-2008.5)):.2f} mm")

    # Analytic upper bounds on 2020-2050 rise from stated 2030/2040 rates (ref-independent!)
    print(f"From r(2030)=5.0, r(2040)=5.8: 15*(r2030+r2040):")
    print(f"  Rounding max: 15*(5.05+5.85) = {15*(5.05+5.85):.2f} mm (< 168.5)")
    print(f"  Truncation max: 15*(5.10+5.90) = {15*(5.10+5.90):.2f} mm (< 169.0)")

    # Max 2020-2050 rise from Table 1 last row (b=3.3, a=0.08) alone:
    print(f"From Table 1 last row (3.3, 0.08) alone:")
    print(f"  Rounding max (3.35, 0.085): {30*(3.35 + 0.085*(2035-2008.5)):.2f} mm")
    print(f"  Truncation (3.31, 0.088): {30*(3.31 + 0.088*(2035-2008.5)):.2f} mm")

    # Timing milestones: b=3.3, a=0.08 from t=1993.0
    def solve_dt(target_mm, b=3.3, a=0.08, t0=1993.0, tref=2008.5):
        r0 = b + a * (t0 - tref)
        # 0.5*a*x^2 + r0*x - target = 0
        disc = r0**2 + 2*a*target_mm
        return (-r0 + np.sqrt(disc)) / a
    x30, x60, x90 = solve_dt(30), solve_dt(60), solve_dt(90)
    print(f"Milestones (b=3.3, a=0.08): 30mm={x30:.2f}yr, +60mm={x60-x30:.2f}yr, +90mm={x90-x60:.2f}yr (paper: 12, 9, 7.5)")

    # Table 1 rows 1-6 under t_ref=2008.5 vs t_ref=own midpoint (rounding)
    tbl = [
        (2017.99, 3.3, 0.09, 171),
        (2018.99, 3.3, 0.09, 168),
        (2019.99, 3.3, 0.09, 174),
        (2020.99, 3.3, 0.09, 169),
        (2021.99, 3.3, 0.08, 165),
        (2022.99, 3.3, 0.08, 158),
        (2024.00, 3.3, 0.08, 169),
    ]
    print("Table 1 internal check (rounding +/-0.05 on b, +/-0.005 on a):")
    for end, b0, a0, rise0 in tbl:
        lo_085 = 30 * ((b0 - 0.05) + (a0 - 0.005) * (2035 - 2008.5))
        hi_085 = 30 * ((b0 + 0.05) + (a0 + 0.005) * (2035 - 2008.5))
        mid = 0.5 * (1993.0 + end)
        lo_mid = 30 * ((b0 - 0.05) + (a0 - 0.005) * (2035 - mid))
        hi_mid = 30 * ((b0 + 0.05) + (a0 + 0.005) * (2035 - mid))
        ok_085 = (lo_085 - 0.5 <= rise0 <= hi_085 + 0.5)
        ok_mid = (lo_mid - 0.5 <= rise0 <= hi_mid + 0.5)
        print(f"  {end:.2f} (obs {rise0}): ref2008.5=[{lo_085:.1f},{hi_085:.1f}] ({ok_085}) | refMid({mid:.3f})=[{lo_mid:.1f},{hi_mid:.1f}] ({ok_mid})")


def dataset_checks(data_dir):
    print("\n=== B. INDEPENDENT OLS FITS ON ZENODO DATA ===")
    files = {
        "V101": os.path.join(data_dir, "V101_GMSL_NASA_Trajectory_Extrapolation_2022_V101.txt"),
        "V201": os.path.join(data_dir, "V201_GMSL_NASA_Trajectory_Extrapolation_2024_V201.txt"),
        "2025": os.path.join(data_dir, "2025_GMSL_extrap_1993_2050.2025_03_11.txt"),
        "2026": os.path.join(data_dir, "2026_GMSL_extrap_1993_2050.2026_02_05.txt"),
    }
    loaded = {}
    for k, p in files.items():
        t, y, fit_col = load_zenodo(p)
        loaded[k] = (t, y, fit_col)
        # Positive control: compare full-record OLS quadratic with authors' col 3
        t_mid = 0.5 * (t[0] + t[-1])
        a_all, b_all, c_all, yhat = fit_quad(t, y, t_ref=t_mid)
        valid = fit_col < 90000
        rms = float(np.sqrt(np.mean((yhat[valid] - fit_col[valid]) ** 2)))
        # Window 1993.0 - 2024.0
        m = (t >= 1993.0) & (t <= 2024.0)
        a, b, c, _ = fit_quad(t[m], y[m], t_ref=2008.5)
        a_s, b_s, _, _ = fit_quad(t[m], y[m], t_ref=2008.5, seasonal=True)
        r93 = b + a * (1993.0 - 2008.5)
        r24 = b + a * (2024.0 - 2008.5)
        print(f"{k}: n={m.sum()}, t=[{t[m][0]:.3f}, {t[m][-1]:.3f}], author-fit RMS={rms:.3f} mm")
        print(f"  g=0.0: a={a:.4f} (seas:{a_s:.4f}, diff={a_s-a:+.5f}), b(2008.5)={b:.3f}, r1993={r93:.2f}, r2024={r24:.2f}, ratio={r24/r93:.3f}")
        print(f"  g=0.3: a={a:.4f}, b(2008.5)={b+0.3:.3f}, r1993={r93+0.3:.2f}, r2024={r24+0.3:.2f}, ratio={(r24+0.3)/(r93+0.3):.3f}")
        if k == "V201":
            rise_fit = 0.5 * a * ((2024.0 - 2008.5)**2 - (1993.0 - 2008.5)**2) + b * (2024.0 - 1993.0)
            rise_ep = y[m][-1] - y[m][0]
            print(f"  V201 1993-2024 total rise: fit(g=0)={rise_fit:.1f} mm, fit(g=0.3)={rise_fit+0.3*31:.1f} mm, endpts={rise_ep:.1f} mm, endpts+0.3*31={rise_ep+9.3:.1f} mm")

    print("\n=== C. TABLE 1 ROW-BY-ROW (g=0, ref=2008.5) ===")
    ends = [2017.99, 2018.99, 2019.99, 2020.99, 2021.99, 2022.99, 2024.00]
    paper_a = [0.09, 0.09, 0.09, 0.09, 0.08, 0.08, 0.08]
    paper_r = [171, 168, 174, 169, 165, 158, 169]
    v101_b085, v101_bmid = [], []
    for e, pa, pr in zip(ends, paper_a, paper_r):
        out = f"end={e:.2f} (paper {pa:.2f}/{pr}):"
        for k in ("V101", "V201"):
            t, y, _ = loaded[k]
            if k == "V101" and e > t[-1] + 0.05:
                out += f" | {k}=N/A"
                continue
            m = (t >= 1993.0) & (t <= e)
            a, b, _, _ = fit_quad(t[m], y[m], t_ref=2008.5)
            r20_50 = 30.0 * (b + a * (2035.0 - 2008.5))
            mid = 0.5 * (t[m][0] + t[m][-1])
            _, b_mid, _, _ = fit_quad(t[m], y[m], t_ref=mid)
            if k == "V101":
                v101_b085.append(b)
                v101_bmid.append(b_mid)
            out += f" | {k}: a={a:.4f}, rise={r20_50:.1f}, b085={b:.3f}, bmid={b_mid:.3f}"
        print("  " + out)
    # Mean abs diff vs 3.3 for V101 rows 1-6
    arr085 = np.array(v101_b085)
    arrmid = np.array(v101_bmid)
    print(f"V101 MAD vs 3.3 (ref=2008.5): g=0 -> {np.mean(np.abs(arr085-3.3)):.3f}, g=0.3 -> {np.mean(np.abs(arr085+0.3-3.3)):.3f}")
    print(f"V101 MAD vs 3.3 (ref=mid):    g=0 -> {np.mean(np.abs(arrmid-3.3)):.3f}, g=0.3 -> {np.mean(np.abs(arrmid+0.3-3.3)):.3f}")


if __name__ == "__main__":
    internal_checks()
    dataset_checks(sys.argv[1])