"""Recompute the quadratic GMSL trajectory numbers of Hamlington et al. (2024),
Commun. Earth Environ. 5:601, from the authors' Zenodo GMSL files.

Usage: python gmsl_check.py FILE [FILE ...]
Each FILE is a Zenodo "GMSL trajectory/extrapolation" text file (HDR header;
columns: year, GMSL cm, authors' quadratic fit cm, authors' rate cm/yr, ...;
missing = 99900). Only numpy is needed.
"""
import sys
import numpy as np

TM = 2008.5          # reference epoch stated in Methods
GIA = (0.0, 0.3)     # rate offsets tried for GIA (mm/yr); files say "GIA not applied"


def load(fn):
    rows = [l.split() for l in open(fn) if l.strip() and not l.startswith("HDR")]
    a = np.array([[float(x) for x in r[:6]] for r in rows])
    obs = a[a[:, 1] != 99900]
    return obs[:, 0], obs[:, 1] * 10, obs[:, 2] * 10, obs[:, 3] * 10   # mm, mm/yr


def fit(t, y, tm):
    X = np.column_stack([np.ones_like(t), t - tm, 0.5 * (t - tm) ** 2])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    c, b, acc = coef
    return c, b, acc


def h(t, c, b, acc, tm):
    return c + b * (t - tm) + 0.5 * acc * (t - tm) ** 2


def years_to(level, b0, acc):
    # time after 1993.0 at which b0*T + acc/2*T^2 = level
    return (-b0 + np.sqrt(b0 ** 2 + 2 * acc * level)) / acc


def report(name, b, acc, tm, g):
    bb = b + g
    r = lambda t: bb + acc * (t - tm)
    H = lambda t1, t2: bb * (t2 - t1) + 0.5 * acc * ((t2 - tm) ** 2 - (t1 - tm) ** 2)
    T = [years_to(L, r(1993.0), acc) for L in (30, 60, 90)]
    print(f"  {name} GIA+{g:.1f}: rate@{tm}={bb:.3f} acc={acc:.4f} | rate 1993.0={r(1993.0):.2f} "
          f"2024.0={r(2024.0):.2f} (ratio {r(2024.0)/r(1993.0):.2f}) 2030={r(2030):.2f} 2040={r(2040):.2f} 2050={r(2050):.2f} | "
          f"rise 1993.0-2024.0 (fit)={H(1993.0, 2024.0):.1f} | 2008.5-2050={H(2008.5, 2050):.1f} "
          f"2008.0-2050={H(2008.0, 2050):.1f} 2020-2050={H(2020, 2050):.1f} 2024-2054={H(2024, 2054):.1f} | "
          f"30/60/90 mm at +{T[0]:.1f}, +{T[1]-T[0]:.1f}, +{T[2]-T[1]:.1f} yr")


def paper_internal():
    print("== Paper's own rounded parameters (rate 3.3 at 2008.5, acceleration 0.08 / 0.077)")
    for acc in (0.08, 0.077):
        report("paper", 3.3, acc, TM, 0.0)
    # joint rounding-feasibility scan over (rate at 2008.5, acceleration)
    B, A = np.meshgrid(np.linspace(3.25, 3.35, 401), np.linspace(0.075, 0.085, 401))
    r = lambda t: B + A * (t - TM)
    H = lambda t1, t2: B * (t2 - t1) + 0.5 * A * ((t2 - TM) ** 2 - (t1 - TM) ** 2)
    within = lambda x, v, half: (x >= v - half) & (x < v + half)
    text = {"rate 1993.0=2.1": within(r(1993.0), 2.1, 0.05), "rate 2024.0=4.5": within(r(2024.0), 4.5, 0.05),
            "rate 2030=5.0": within(r(2030), 5.0, 0.05), "rate 2040=5.8": within(r(2040), 5.8, 0.05),
            "rate 2050=6.5": within(r(2050), 6.5, 0.05), "2008.5-2050=205": within(H(2008.5, 2050), 205, 0.5)}
    ok = np.ones_like(B, bool)
    for k, m in text.items():
        ok &= m
        print(f"  feasible after '{k}': {ok.mean()*100:.1f}% of the rounding box")
    if ok.any():
        print(f"  feasible region: rate {B[ok].min():.3f}..{B[ok].max():.3f}, acc {A[ok].min():.4f}..{A[ok].max():.4f}")
        for lab, (t1, t2) in {"2020-2050": (2020, 2050), "2024-2054": (2024, 2054)}.items():
            v = H(t1, t2)[ok]
            print(f"  {lab} change on feasible region: {v.min():.1f}..{v.max():.1f} mm (Table 1 last row / abstract: 169)")
    v = H(2020, 2050)
    print(f"  2020-2050 change over the whole rounding box (rate 3.3, acc 0.08): {v.min():.1f}..{v.max():.1f} mm")
    # truncation instead of rounding: rate in [3.3, 3.4), acc in [0.08, 0.09)
    rise = lambda b, a, tm: 30 * (b + a * (2035 - tm))
    print(f"  truncation box (rate 3.3x, acc 0.08x): 2020-2050 change {rise(3.30, 0.08, TM):.1f}..<{rise(3.40, 0.09, TM):.1f} mm;"
          f" e.g. rate 3.31, acc 0.088 -> {rise(3.31, 0.088, TM):.2f} mm")
    # epoch-free: the rate is linear in t, so 2020-2050 change = 30*r(2035) = 15*(r2030 + r2040)
    print(f"  from the stated 2030/2040 rates (5.0, 5.8): 15*(r2030+r2040) < {15*(5.05+5.85):.1f} (rounding),"
          f" < {15*(5.1+5.9):.1f} (truncation); published 169 needs >= 168.5 (rounding) or >= 169 (truncation)")
    # Table 1 rows: is the published change reachable from the row's rate/acc, for epoch 2008.5 or the record midpoint?
    print("  Table 1 rows from the paper's own rate/acc: end | published | tm=2008.5 rounding | tm=mid rounding | tm=mid truncation")
    for end, a0, pub in ((2017.99, 0.09, 171), (2018.99, 0.09, 168), (2019.99, 0.09, 174), (2020.99, 0.09, 169),
                         (2021.99, 0.08, 165), (2022.99, 0.08, 158), (2024.00, 0.08, 169)):
        mid = 0.5 * (1993.0 + end)
        rr = lambda tm, b0, b1, a_0, a_1: (rise(b0, a_0, tm), rise(b1, a_1, tm))
        cells = [rr(TM, 3.25, 3.35, a0 - 0.005, a0 + 0.005), rr(mid, 3.25, 3.35, a0 - 0.005, a0 + 0.005),
                 rr(mid, 3.30, 3.40, a0, a0 + 0.01)]
        fmt = lambda lo, hi: f"{lo:.1f}..{hi:.1f}" + ("" if lo <= pub + 0.5 and hi >= pub - 0.5 else " (excl.)")
        print(f"    {end:.2f} | {pub} | " + " | ".join(fmt(*c) for c in cells))


def main(files):
    paper_internal()
    for fn in files:
        t, y, yfit, rate = load(fn)
        print(f"== {fn}: {len(t)} points, {t[0]:.3f}..{t[-1]:.3f}")
        # authors' own fit stored in the file (positive control)
        A = np.polyfit(t - TM, rate, 1)
        print(f"  file col4 (authors' fit): rate@2008.5={A[1]:.3f} mm/yr, acc={A[0]:.4f} mm/yr^2, "
              f"col4 first/last={rate[0]:.2f}/{rate[-1]:.2f}")
        sel = (t >= 1993.0) & (t < 2024.0)
        tt, yy = t[sel], y[sel]
        print(f"  window 1993.0-2024.0: {len(tt)} points, {tt[0]:.3f}..{tt[-1]:.3f}")
        c, b, acc = fit(tt, yy, TM)
        print(f"  my OLS fit: rate@2008.5={b:.3f}, acc={acc:.4f}; RMS diff vs file col3 = "
              f"{np.sqrt(np.mean((h(tt, c, b, acc, TM) - yfit[sel]) ** 2)):.2f} mm")
        # sensitivity: fit annual + semiannual harmonics jointly with the quadratic
        w = 2 * np.pi * (tt - TM)
        X = np.column_stack([np.ones_like(tt), tt - TM, 0.5 * (tt - TM) ** 2,
                             np.cos(w), np.sin(w), np.cos(2 * w), np.sin(2 * w)])
        k, *_ = np.linalg.lstsq(X, yy, rcond=None)
        print(f"  with seasonal harmonics: rate@2008.5={k[1]:.3f}, acc={k[2]:.4f}, "
              f"annual amp={np.hypot(k[3], k[4]):.2f} mm, semiannual amp={np.hypot(k[5], k[6]):.2f} mm")
        for g in GIA:
            report("data", b, acc, TM, g)
        # raw rise definitions for the "111 mm"
        a93 = yy[tt < 1994].mean()
        last = (tt >= 2023) & (tt < 2024)
        a23 = yy[last].mean() if last.any() else np.nan
        print(f"  raw rise: last-first={yy[-1]-yy[0]:.1f}; annual mean 2023-1993={a23-a93:.1f}; "
              f"fit 2024.0-1993.0={h(2024.0, c, b, acc, TM)-h(1993.0, c, b, acc, TM):.1f} (no GIA; "
              f"+0.3 mm/yr GIA adds {0.3*31:.1f})")
        # Table 1: fixed start 1993, varying end; rate at 2008.5 and at each record's midpoint
        print("  Table 1 recomputation: end | acc | rate@2008.5 | rate@mid | 2020-2050 (tm=2008.5) "
              "| same +GIA0.3")
        dev = []
        for end in (2017.99, 2018.99, 2019.99, 2020.99, 2021.99, 2022.99, 2024.00):
            s = (t >= 1993.0) & (t <= end)
            if t[s][-1] < end - 0.1:
                continue
            c2, b2, a2 = fit(t[s], y[s], TM)
            mid = 0.5 * (1993.0 + end)
            H = 30 * (b2 + a2 * (2035 - TM))
            print(f"    {end:.2f} | {a2:.4f} | {b2:.3f} | {b2 + a2*(mid-TM):.3f} | {H:.1f} | {H+9:.1f}")
            dev.append((b2, b2 + a2 * (mid - TM)))
        d = np.array(dev)
        print("  mean |rate - 3.3| over these rows: " + ", ".join(
            f"{lab} GIA+{g:.1f}={np.mean(np.abs(d[:, k] + g - 3.3)):.3f}"
            for k, lab in ((0, "@2008.5"), (1, "@mid")) for g in GIA))


if __name__ == "__main__":
    main(sys.argv[1:])
