#!/usr/bin/env python3
"""Independently verify algebraic Student-t tests, arithmetic checks, Eq. (8)
consistency, and regressions on the digitized Fig. 7 TSV for OpenSciLang record
20261226-072815-gavinnull-43d4 (Han et al., 2021, ESSD 13, 3513-3524).

Pure Python standard library (zero numpy/scipy dependency).
Does NOT execute any author-supplied code.
Reads Fig. 7 digitized values from the target's TSV file (data only; cited CC BY 4.0).
"""

from collections import defaultdict
import math
import sys


def t_pdf(x: float, df: int) -> float:
    return math.gamma((df + 1) / 2.0) / (math.sqrt(df * math.pi) * math.gamma(df / 2.0)) * (1.0 + x * x / df) ** (-(df + 1) / 2.0)


def t_two_sided_p(t_abs: float, df: int, steps: int = 4000) -> float:
    """High-accuracy composite Simpson integration of Student-t PDF on [-|t|, |t|]."""
    t_abs = abs(t_abs)
    if t_abs == 0.0:
        return 1.0
    n = steps if steps % 2 == 0 else steps + 1
    h = t_abs / n
    s = t_pdf(0.0, df) + t_pdf(t_abs, df)
    for k in range(1, n):
        s += (4.0 if k % 2 == 1 else 2.0) * t_pdf(k * h, df)
    cdf_half = (h / 3.0) * s
    return max(0.0, min(1.0, 1.0 - 2.0 * cdf_half))


def t_crit_two_sided(df: int, alpha: float = 0.05) -> float:
    lo, hi = 0.0, 10.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if t_two_sided_p(mid, df) > alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def alg_test(slope: float, sd: float, n: int = 18):
    df = n - 2
    sxx = sum((i - (n - 1) / 2.0) ** 2 for i in range(n))
    sse = (n - 1) * sd * sd - slope * slope * sxx
    se_b = math.sqrt((sse / df) / sxx)
    t_val = slope / se_b
    p2 = t_two_sided_p(t_val, df)
    tc = t_crit_two_sided(df)
    # Max SD for |t| >= tc: b^2 * sxx / ((sse/df)) >= tc^2 => sse <= b^2 * sxx * df / tc^2
    sd_max = math.sqrt((slope * slope * sxx * (1.0 + df / (tc * tc))) / (n - 1))
    return t_val, p2, p2 / 2.0, sd_max


def ols(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    res = [y - (a + b * x) for x, y in zip(xs, ys)]
    sse = sum(r * r for r in res)
    sd_s = math.sqrt(sum((y - my) ** 2 for y in ys) / (n - 1))
    sd_p = math.sqrt(sum((y - my) ** 2 for y in ys) / n)
    se_b = math.sqrt((sse / (n - 2)) / sxx)
    t_val = b / se_b
    p2 = t_two_sided_p(t_val, n - 2)
    return a, b, sd_s, sd_p, t_val, p2, res


def newey_west_lag1(xs, res):
    n = len(xs)
    mx = sum(xs) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    xc = [x - mx for x in xs]
    g0 = sum((xc[i] * res[i]) ** 2 for i in range(n))
    g1 = sum(xc[i] * res[i] * xc[i - 1] * res[i - 1] for i in range(1, n))
    # Bartlett lag-1 weight = 0.5, small-sample factor n/(n-2)
    meat = g0 + 2.0 * 0.5 * g1
    var_b = (n / (n - 2)) * meat / (sxx * sxx)
    return math.sqrt(var_b)


def mann_kendall_p(ys):
    n = len(ys)
    s = 0
    for i in range(n):
        for j in range(i + 1, n):
            d = ys[j] - ys[i]
            if d > 0:
                s += 1
            elif d < 0:
                s -= 1
    var_s = n * (n - 1) * (2 * n + 5) / 18.0
    if s > 0:
        z = (s - 1.0) / math.sqrt(var_s)
    elif s < 0:
        z = (s + 1.0) / math.sqrt(var_s)
    else:
        z = 0.0
    return math.erfc(abs(z) / math.sqrt(2.0)), s, z


def main() -> int:
    tsv_path = sys.argv[1] if len(sys.argv) > 1 else "../20261226-072815-gavinnull-43d4/fig7_digitized.tsv"
    n = 18
    sxx = sum((i - (n - 1) / 2.0) ** 2 for i in range(n))
    tc = t_crit_two_sided(16)
    print(f"n={n}, df=16, S_xx={sxx}, |t_crit(0.05)|={tc:.6f}")

    print("\n=== 1. Algebraic conditional t-test (from published slope and +-SD) ===")
    for label, slope, sd in [
        ("Entire (SD=23)", -1.45, 23.0),
        ("Entire (SD=22)", -1.45, 22.0),
        ("Spring (SD=10)", -0.82, 10.0),
        ("Summer (SD=12)", -0.79, 12.0),
    ]:
        tv, p2, p1, sdm = alg_test(slope, sd, n)
        print(f"  {label}: t={tv:.4f}, p_two={p2:.4f}, p_one={p1:.4f}, max_SD_for_p05={sdm:.2f}")

    print("\n=== 2. Arithmetic checks (Sections 3.2, 3.3, 5) ===")
    print(f"  140+256+84+34 = {140+256+84+34} mm (Sec 5: 515, Sec 3.2: 496, diff={514-496})")
    print(f"  1287.5/2.5 = {1287.5/2.5:.2f} mm; 1238.3/2.5 = {1238.3/2.5:.2f} mm")
    print(f"  (140+256)/496 = {396/496*100:.2f}%; (140+256)/514 = {396/514*100:.2f}% (paper: 75.7%)")
    print(f"  (-5.52 + 2.62)/2 = {(-5.52+2.62)/2:.3f} (paper whole-TP: -1.45)")

    print("\n=== 3. Eq. (8) flat-terrain (lambda=0) self-consistency ===")
    h, z0m, z0h = 100.0, 0.05, 0.005
    # Exact published Eq. (8): ln(h/(2*z0h_eff)+1) = ln(h/(2*z0h)+1) * ln(h/(2*z0m)+1) / ln(h/z0m_eff+1)
    # At lambda=0, Eq. (7) gives z0m_eff = z0m.
    ratio = math.log(h / (2.0 * z0m) + 1.0) / math.log(h / z0m + 1.0)
    lhs_val = math.log(h / (2.0 * z0h) + 1.0) * ratio
    z0h_eff = h / (2.0 * (math.exp(lhs_val) - 1.0))
    print(f"  h={h}, z0m={z0m}, z0h={z0h}")
    print(f"  ratio ln(h/(2z0m)+1)/ln(h/z0m+1) = {ratio:.6f}")
    print(f"  z0h_eff = {z0h_eff:.6f} m (relative change: {(z0h_eff/z0h - 1.0)*100:+.2f}%)")

    print("\n=== 4. OLS & Mann-Kendall on digitized Fig. 7 TSV ===")
    series = defaultdict(dict)
    with open(tsv_path, encoding="utf-8") as f:
        for ln in f:
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            parts = ln.split("\t")
            series[parts[0]][int(parts[1])] = float(parts[2])

    years = list(range(2001, 2019))
    for name in ("Entire", "West", "East", "Spring", "Summer", "Autumn", "Winter"):
        ys = [series[name][y] for y in years]
        _, b, sd_s, sd_p, tv, p2, res = ols(years, ys)
        mk_p, mk_s, _ = mann_kendall_p(ys)
        print(f"  {name:7s}: slope={b:+.3f}, sd_s={sd_s:.2f}, sd_p={sd_p:.2f}, t={tv:+.3f}, p_t={p2:.4f}, p_MK={mk_p:.4f}")
        if name == "Entire":
            # Lag-1 autocorrelation of residuals
            num = sum(res[i] * res[i - 1] for i in range(1, n))
            den = sum(r * r for r in res)
            r1 = num / den
            se_nw = newey_west_lag1(years, res)
            t_nw = b / se_nw
            p_nw = t_two_sided_p(t_nw, n - 2)
            print(f"    lag-1 residual autocorr={r1:.4f}, NW(lag-1) t={t_nw:.3f}, p={p_nw:.4f}")

    # 5. West/East combination weight w in Entire = w*West + (1-w)*East
    ent = [series["Entire"][y] for y in years]
    wst = [series["West"][y] for y in years]
    est = [series["East"][y] for y in years]
    diff = [w - e for w, e in zip(wst, est)]
    rhs = [en - e for en, e in zip(ent, est)]
    w_hat = sum(d * r for d, r in zip(diff, rhs)) / sum(d * d for d in diff)
    rms_hat = math.sqrt(sum((en - (w_hat * w + (1 - w_hat) * e)) ** 2 for en, w, e in zip(ent, wst, est)) / n)
    rms_408 = math.sqrt(sum((en - (0.408 * w + 0.592 * e)) ** 2 for en, w, e in zip(ent, wst, est)) / n)
    reweighted = [0.408 * w + 0.592 * e for w, e in zip(wst, est)]
    _, b_rw, _, _, t_rw, p_rw, _ = ols(years, reweighted)
    print("\n=== 5. West/East combination weight ===")
    print(f"  OLS w = {w_hat:.4f}, RMS = {rms_hat:.3f} mm")
    print(f"  RMS at w=0.408 = {rms_408:.3f} mm")
    print(f"  Reweighted (0.408/0.592): slope={b_rw:+.3f}, t={t_rw:+.3f}, p={p_rw:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
