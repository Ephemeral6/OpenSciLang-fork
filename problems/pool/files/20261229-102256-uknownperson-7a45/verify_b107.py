"""Standalone verification script for 20261226-083952-gavinnull-b107.

Usage:
    python verify_b107.py table2.tsv

Data source: Table 2 of Xiu et al. (2022), Front. Energy Res. 10:970051,
doi:10.3389/fenrg.2022.970051 (CC BY 4.0), extracted from the published HTML.
"""
import csv
import math
import sys
import numpy as np
from scipy.optimize import brentq, curve_fit
from scipy.stats import spearmanr


def load_table(path):
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            rows.append({
                "no": int(r["No"]),
                "T": float(r["T_degC"]),
                "S": float(r["S_permille"]),
                "rho": float(r["rho_gcm3"]),
                "vb": float(r["vb_permille"]),
                "va": float(r["va_permille"]),
                "vT": float(r["vT_permille"]),
                "rate": None if r["rate_per_s"] == "-" else float(r["rate_per_s"]),
                "sigma_f": float(r["sigma_f_MPa"]),
                "E_f": None if r["E_f_GPa"] == "-" else float(r["E_f_GPa"]),
                "depth": r["depth_cm"],
            })
    return rows


def r2_score(y, yhat):
    return 1.0 - float(np.sum((y - yhat) ** 2) / np.sum((y - np.mean(y)) ** 2))


def eq13_model(X, a, b, c):
    v, rt = X
    return a * np.exp(b * v) * (rt ** c)


def fit_eq13(subset, label, B_ll):
    vT = np.array([r["vT"] for r in subset])
    rt = np.array([r["rate"] for r in subset])
    Ef = np.array([r["E_f"] for r in subset])

    popt, _ = curve_fit(eq13_model, (vT, rt), Ef, p0=[33.0, -0.011, 0.17], maxfev=20000)
    yhat_nl = eq13_model((vT, rt), *popt)
    r2_nl = r2_score(Ef, yhat_nl)
    u_nl_fix = (4.53 ** 2) / (4000.0 * (popt[1] ** 2)) if popt[1] < 0 else float("nan")
    u_nl_ll = (B_ll ** 2) / (4000.0 * (popt[1] ** 2)) if popt[1] < 0 else float("nan")

    Xmat = np.column_stack([np.ones(len(vT)), vT, np.log(rt)])
    beta, *_ = np.linalg.lstsq(Xmat, np.log(Ef), rcond=None)
    a_l, b_l, c_l = math.exp(beta[0]), beta[1], beta[2]
    yhat_l = eq13_model((vT, rt), a_l, b_l, c_l)
    u_l_fix = (4.53 ** 2) / (4000.0 * (b_l ** 2)) if b_l < 0 else float("nan")

    print(f"[{label}, n={len(subset)}]")
    print(f"  NL:  a={popt[0]:.4f}, b={popt[1]:.6f}, c={popt[2]:.4f}, R2_lin={r2_nl:.4f}, u*(B=4.53)={u_nl_fix:.2f}, u*(B_ll)={u_nl_ll:.2f}")
    print(f"  Log: a={a_l:.4f}, b={b_l:.6f}, c={c_l:.4f}, R2_lin={r2_score(Ef, yhat_l):.4f}, R2_log={r2_score(np.log(Ef), np.log(yhat_l)):.4f}, u*(B=4.53)={u_l_fix:.2f}")
    return popt, (a_l, b_l, c_l)


def pair_counts(group, max_rate_ratio=None):
    dec = inc = tot = 0
    for i in range(len(group)):
        for j in range(i + 1, len(group)):
            a, b = group[i], group[j]
            if a["T"] == b["T"] and a["depth"] == b["depth"]:
                if max_rate_ratio is not None:
                    rr = max(a["rate"] / b["rate"], b["rate"] / a["rate"])
                    if rr > max_rate_ratio:
                        continue
                tot += 1
                if b["ratio_1e5"] < a["ratio_1e5"]:
                    dec += 1
                elif b["ratio_1e5"] > a["ratio_1e5"]:
                    inc += 1
    return dec, inc, tot


def main():
    tsv = sys.argv[1] if len(sys.argv) > 1 else "xiu2022_table2_html.tsv"
    rows = load_table(tsv)
    print(f"Loaded {len(rows)} rows")
    max_sum_err = max(abs((r["vb"] + r["va"]) - r["vT"]) for r in rows)
    missing = [r["no"] for r in rows if r["rate"] is None or r["E_f"] is None]
    mean_vT = float(np.mean([r["vT"] for r in rows]))
    print(f"Max |v_b + v_a - v_T| = {max_sum_err:.4f} permille")
    print(f"Mean v_T (42 rows) = {mean_vT:.4f} permille; printed Eq.(10) at 59.79 = {2.99*math.exp(-4.53*math.sqrt(59.79/1000.0)):.4f} MPa")
    print(f"Missing rate/E_f rows = {missing}")

    # Printed coefficients
    A_p, B_p = 2.99, 4.53
    a_p, b_p, c_p = 33.31, -1.14e-2, 0.17

    def ratio_u(u, eps=1e-5):
        return 1000.0 * (A_p * math.exp(-B_p * math.sqrt(u / 1000.0))) / (a_p * math.exp(b_p * u) * (eps ** c_p))

    u_ana = (B_p ** 2) / (4000.0 * (b_p ** 2))
    u_num = brentq(lambda u: -B_p / (2.0 * math.sqrt(1000.0 * u)) - b_p, 1.0, 200.0)
    u_lo = (4.525 ** 2) / (4000.0 * (0.01145 ** 2))
    u_hi = (4.535 ** 2) / (4000.0 * (0.01135 ** 2))
    print("\n=== PRINTED RATIO MINIMUM ===")
    print(f"u* analytical = {u_ana:.6f} permille")
    print(f"u* brentq     = {u_num:.6f} permille")
    print(f"Last-digit rounding range = [{u_lo:.4f}, {u_hi:.4f}] permille")

    p_star = ratio_u(u_ana, 1e-5)
    p_3156 = ratio_u(31.56, 1e-5)
    print(f"\n=== DESCRIPTIVE NUMBERS (eps=1e-5 s^-1) ===")
    print(f"Pred at u* = {p_star:.4f} ue; at 31.56 permille = {p_3156:.4f} ue (+{100.0*(p_3156-p_star)/p_star:.4f}%)")
    for eps in (1e-6, 1e-5, 1e-4):
        grid = np.linspace(38.0, 41.0, 3001)
        u_min = grid[int(np.argmin([ratio_u(u, eps) for u in grid]))]
        print(f"  eps={eps:.0e}: grid argmin={u_min:.4f} permille, val={ratio_u(u_min, eps):.4f} ue")

    valid = [r for r in rows if r["rate"] is not None and r["E_f"] is not None]
    for r in valid:
        r["ratio_1e5"] = 1000.0 * (r["sigma_f"] / r["E_f"]) * ((r["rate"] / 1e-5) ** c_p)
    left = sorted([r for r in valid if r["vT"] < u_ana], key=lambda r: r["vT"])
    right = sorted([r for r in valid if r["vT"] >= u_ana], key=lambda r: r["vT"])
    print(f"Valid n={len(valid)}; left n={len(left)} {[r['no'] for r in left]}, range={min(r['ratio_1e5'] for r in left):.2f}-{max(r['ratio_1e5'] for r in left):.2f} ue; right n={len(right)}")
    ld, _, lt = pair_counts(left)
    _, ri, rt = pair_counts(right)
    ld2, _, lt2 = pair_counts(left, 2.0)
    _, ri2, rt2 = pair_counts(right, 2.0)
    print(f"Pairs (same T, depth): left dec {ld}/{lt}, right inc {ri}/{rt}")
    print(f"Pairs (rate ratio <=2): left dec {ld2}/{lt2}, right inc {ri2}/{rt2}")
    sl = spearmanr([r["vT"] for r in left], [r["ratio_1e5"] for r in left])
    sr = spearmanr([r["vT"] for r in right], [r["ratio_1e5"] for r in right])
    print(f"Spearman left:  rho={sl.statistic:.4f}, p={sl.pvalue:.4f}, n={len(left)}")
    print(f"Spearman right: rho={sr.statistic:.4f}, p={sr.pvalue:.4f}, n={len(right)}")

    # Eq. (10) refit
    sqrt_v42 = np.sqrt(np.array([r["vT"] for r in rows]) / 1000.0)
    sf42 = np.array([r["sigma_f"] for r in rows])
    sl10, int10 = np.polyfit(sqrt_v42, np.log(sf42), 1)
    A_ll, B_ll = math.exp(int10), -sl10
    yhat_ll = A_ll * np.exp(-B_ll * sqrt_v42)
    popt10, _ = curve_fit(lambda x, A, B: A * np.exp(-B * x), sqrt_v42, sf42, p0=[3.0, 4.5])
    yhat_nl10 = popt10[0] * np.exp(-popt10[1] * sqrt_v42)
    print("\n=== EQ (10) REFIT (n=42) ===")
    print(f"Log-linear: A={A_ll:.4f}, B={B_ll:.4f}, R2_lin={r2_score(sf42, yhat_ll):.4f}, R2_log={r2_score(np.log(sf42), np.log(yhat_ll)):.4f}")
    print(f"Nonlinear:  A={popt10[0]:.4f}, B={popt10[1]:.4f}, R2_lin={r2_score(sf42, yhat_nl10):.4f}, R2_log={r2_score(np.log(sf42), np.log(yhat_nl10)):.4f}")

    # Eq. (13) refits
    vT36 = np.array([r["vT"] for r in valid])
    rt36 = np.array([r["rate"] for r in valid])
    Ef36 = np.array([r["E_f"] for r in valid])
    yhat_pr = eq13_model((vT36, rt36), a_p, b_p, c_p)
    print("\n=== EQ (13) REFIT ===")
    print(f"Printed Eq.(13) on 36 rows: R2_lin={r2_score(Ef36, yhat_pr):.4f}, R2_log={r2_score(np.log(Ef36), np.log(yhat_pr)):.4f}")
    p_all, _ = fit_eq13(valid, "All valid", B_ll)
    fit_eq13([r for r in valid if r["vT"] <= 90.0], "Drop vT>90", B_ll)
    fit_eq13([r for r in valid if r["E_f"] >= 0.5], "Drop Ef<0.5", B_ll)
    fit_eq13([r for r in valid if r["no"] != 38], "Drop row 38", B_ll)
    fit_eq13([r for r in valid if r["no"] != 32], "Drop row 32", B_ll)
    print(f"u*(both NL refit: B={popt10[1]:.4f}, b={p_all[1]:.6f}) = {(popt10[1]**2)/(4000.0*(p_all[1]**2)):.4f} permille")

    rng_r = np.random.default_rng(42)
    bs_r = []
    for _ in range(300):
        ef_p = np.clip(Ef36 + rng_r.uniform(-0.005, 0.005, len(Ef36)), 0.01, None)
        rt_p = rt36 * rng_r.uniform(0.995, 1.005, len(rt36))
        p, _ = curve_fit(eq13_model, (vT36, rt_p), ef_p, p0=[32.6, -0.013, 0.165], maxfev=10000)
        bs_r.append(p[1])
    print(f"Rounding perturbation (n=300): b in [{min(bs_r):.6f}, {max(bs_r):.6f}]")

    # Bootstrap 2000 trials (Eq. 10 log-linear + Eq. 13 NL)
    rng = np.random.default_rng(20261229)
    u_boot_ll = []
    fail_ll = 0
    for _ in range(2000):
        i42 = rng.integers(0, len(rows), size=len(rows))
        i36 = rng.integers(0, len(valid), size=len(valid))
        sl_b, _ = np.polyfit(sqrt_v42[i42], np.log(sf42[i42]), 1)
        B_b = -sl_b
        try:
            p, _ = curve_fit(eq13_model, (vT36[i36], rt36[i36]), Ef36[i36], p0=[32.59, -0.0134, 0.165], maxfev=10000)
            if B_b > 0 and p[1] < 0:
                u_boot_ll.append((B_b ** 2) / (4000.0 * (p[1] ** 2)))
            else:
                fail_ll += 1
        except Exception:
            fail_ll += 1
    u_boot_ll = np.array(u_boot_ll)
    p25, p50, p975 = np.percentile(u_boot_ll, [2.5, 50.0, 97.5])
    print(f"\n=== BOOTSTRAP 2000 (Eq.10 log-linear + Eq.13 NL, valid={len(u_boot_ll)}, fail/nonneg={fail_ll}) ===")
    print(f"u* 2.5/50/97.5 pct = {p25:.2f} / {p50:.2f} / {p975:.2f} permille; in [30,95] = {100.0*np.mean((u_boot_ll>=30)&(u_boot_ll<=95)):.1f}%")

    # Bootstrap 2000 trials (both NL)
    rng2 = np.random.default_rng(12345)
    u_boot_nl = []
    fail_nl = 0
    for _ in range(2000):
        i42 = rng2.integers(0, len(rows), size=len(rows))
        i36 = rng2.integers(0, len(valid), size=len(valid))
        try:
            p10, _ = curve_fit(lambda x, A, B: A * np.exp(-B * x), sqrt_v42[i42], sf42[i42], p0=[2.9, 4.3], maxfev=5000)
            p13, _ = curve_fit(eq13_model, (vT36[i36], rt36[i36]), Ef36[i36], p0=[32.6, -0.0134, 0.165], maxfev=8000)
            if p10[1] > 0 and p13[1] < 0:
                u_boot_nl.append((p10[1] ** 2) / (4000.0 * (p13[1] ** 2)))
            else:
                fail_nl += 1
        except Exception:
            fail_nl += 1
    u_boot_nl = np.array(u_boot_nl)
    q25, q50, q975 = np.percentile(u_boot_nl, [2.5, 50.0, 97.5])
    print(f"=== BOOTSTRAP 2000 (both NL, valid={len(u_boot_nl)}, fail/nonneg={fail_nl}) ===")
    print(f"u* 2.5/50/97.5 pct = {q25:.2f} / {q50:.2f} / {q975:.2f} permille; in [30,95] = {100.0*np.mean((u_boot_nl>=30)&(u_boot_nl<=95)):.1f}%")


if __name__ == "__main__":
    main()
