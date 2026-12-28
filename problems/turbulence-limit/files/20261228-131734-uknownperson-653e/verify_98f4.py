"""Independent verification script for OpenSciLang record 20261227-013328-gavinnull-98f4.

Usage:
    python verify_98f4.py <path-to-rome-stat_new-dir>

Downloads are not performed here; pass the directory containing:
    Pipe_profiles_Retau{500,1140,2000,3000,6000,12000}.dat
from https://newton.dma.uniroma1.it/pipe/stat_new/ (CC BY 4.0).
"""
import hashlib
import math
import sys
from pathlib import Path
import numpy as np
from scipy import stats

# From Rome README.txt CASES table (2024-2025 current release)
CASES = [
    ("B", "Pipe_profiles_Retau500.dat", 495.6, 192.9),
    ("C", "Pipe_profiles_Retau1140.dat", 1132.2, 50.4),
    ("D", "Pipe_profiles_Retau2000.dat", 1972.0, 45.1),
    ("E", "Pipe_profiles_Retau3000.dat", 3026.8, 26.9),
    ("F", "Pipe_profiles_Retau6000.dat", 6006.4, 18.2),
    ("G", "Pipe_profiles_Retau12000.dat", 12054.5, 6.99),
]

# Yao et al. (2023) values cited from pipe-y5197-drift / 20261226-151209-ephemeral6-e743
# (Zenodo 22769112 archives were not re-downloaded in this lightweight check.)
YAO = [
    ("Y549", 549.0, 7.59121, 0.02168),
    ("Y998", 998.0, 7.96943, 0.01841),
    ("Y2001", 2001.0, 8.52247, 0.02162),
    ("Y5197", 5197.0, 9.11501, 0.01969),
]

SCENARIOS = {
    "S1": (0.0625, 0.0),
    "S2": (0.125, 0.0),
    "S2b": (0.125, 0.025),
    "S3": (0.125, 0.077),
}


def load_profile(path: Path):
    rows = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("%") or s.startswith("#") or s.startswith("*"):
                continue
            rows.append([float(x) for x in s.split()])
    arr = np.asarray(rows, dtype=np.float64)
    return arr[:, 0], arr[:, 3]  # y+, <u_z' u_z'>+


def quad_peak_3pt(y, v, y_lo=5.0, y_hi=40.0):
    mask = (y >= y_lo) & (y <= y_hi)
    idx_candidates = np.nonzero(mask)[0]
    i = idx_candidates[int(np.argmax(v[idx_candidates]))]
    if i == 0 or i == len(y) - 1 or not (mask[i - 1] and mask[i + 1]):
        raise ValueError(f"Peak at window boundary: idx={i}, y={y[i]}")
    ys = y[i - 1 : i + 2]
    vs = v[i - 1 : i + 2]
    d = ys - ys[1]
    A = np.column_stack([d**2, d, np.ones(3)])
    a, b, c = np.linalg.solve(A, vs)
    if a >= 0.0:
        raise ValueError(f"Parabola not concave down: a={a}")
    d_peak = -b / (2.0 * a)
    return float(y[i]), float(v[i]), float(ys[1] + d_peak), float(a * d_peak**2 + b * d_peak + c)


def rome_sigma(T, s, e):
    return math.sqrt((s**2) / T + 0.004**2 + e**2)


def wls_fit_linear(X, y, sigma):
    w = 1.0 / (sigma**2)
    XtW = X.T * w
    cov = np.linalg.inv(XtW @ X)
    beta = cov @ (XtW @ y)
    resid = y - X @ beta
    chi2 = float(np.sum((resid / sigma) ** 2))
    df = len(y) - X.shape[1]
    se = np.sqrt(np.diag(cov))
    p = float(stats.chi2.sf(chi2, df)) if df > 0 else float("nan")
    return beta, se, chi2, df, p, resid


def wls_fixed_gamma(x, y, sigma, gamma):
    w = 1.0 / (sigma**2)
    adj = y + gamma * x
    pinf = float(np.sum(w * adj) / np.sum(w))
    se_pinf = float(1.0 / math.sqrt(np.sum(w)))
    resid = y - (pinf - gamma * x)
    chi2 = float(np.sum((resid / sigma) ** 2))
    df = len(y) - 1
    p = float(stats.chi2.sf(chi2, df))
    return pinf, se_pinf, chi2, df, p, resid


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python verify_98f4.py <path-to-rome-stat_new-dir>")
    rome_dir = Path(sys.argv[1])

    print("=== 1. Rome peaks & SHA-256 ===")
    names, re_list, T_list, yp_list, p_list = [], [], [], [], []
    raw_profiles = {}
    for name, fn, retau, T in CASES:
        path = rome_dir / fn
        sha = hashlib.sha256(path.read_bytes()).hexdigest()
        y, v = load_profile(path)
        raw_profiles[name] = (y, v)
        yg, vg, yq, vq = quad_peak_3pt(y, v)
        names.append(name)
        re_list.append(retau)
        T_list.append(T)
        yp_list.append(yq)
        p_list.append(vq)
        print(
            f"{name} {fn} sha256={sha} Re={retau} T={T} "
            f"grid=({yg:.5f},{vg:.6f}) quad=({yq:.5f},{vq:.6f})"
        )

    re_arr = np.asarray(re_list, dtype=np.float64)
    T_arr = np.asarray(T_list, dtype=np.float64)
    yp_arr = np.asarray(yp_list, dtype=np.float64)
    p_arr = np.asarray(p_list, dtype=np.float64)
    x_arr = re_arr ** (-0.25)

    yao_names = [r[0] for r in YAO]
    yao_re = np.asarray([r[1] for r in YAO], dtype=np.float64)
    yao_p = np.asarray([r[2] for r in YAO], dtype=np.float64)
    yao_sfile = np.asarray([r[3] for r in YAO], dtype=np.float64)
    yao_x = yao_re ** (-0.25)
    yao_sig = np.sqrt(yao_sfile**2 + 0.004**2)

    print("\n=== 2. Zero-parameter predictions (obs - pred) ===")
    for mname, pinf, gam in [
        ("CS21", 11.5, 19.32),
        ("CS22pipe", 11.5, 19.30),
        ("CS21a49", 12.25, 20.58),
    ]:
        pred = pinf - gam * x_arr
        res = p_arr - pred
        rms_bg = float(np.sqrt(np.mean(res**2)))
        rms_cg = float(np.sqrt(np.mean(res[1:] ** 2)))
        mean_cg = float(np.mean(res[1:]))
        sd_cg = float(np.std(res[1:], ddof=1))
        print(f"\n{mname}: Pinf={pinf:.4f} gam={gam:.4f}")
        print("  pred:", " ".join(f"{n} {v:.4f}" for n, v in zip(names, pred)))
        print("  obs-pred:", " ".join(f"{n} {v:+.4f}" for n, v in zip(names, res)))
        print(
            f"  rms B-G={rms_bg:.4f} rms C-G={rms_cg:.4f} "
            f"mean C-G={mean_cg:+.4f} sd C-G(ddof=1)={sd_cg:.4f}"
        )
        for sname, (s, e) in SCENARIOS.items():
            sig = np.asarray([rome_sigma(T, s, e) for T in T_arr])
            chi2_bg = float(np.sum((res / sig) ** 2))
            p_bg = float(stats.chi2.sf(chi2_bg, 6))
            chi2_cg = float(np.sum((res[1:] / sig[1:]) ** 2))
            p_cg = float(stats.chi2.sf(chi2_cg, 5))
            print(
                f"  {sname}: chi2 B-G={chi2_bg:.1f}/6 (p={p_bg:.3g})  "
                f"C-G={chi2_cg:.1f}/5 (p={p_cg:.3g})"
            )
        y_res = yao_p - (pinf - gam * yao_x)
        print("  Yao obs-pred:", " ".join(f"{n} {v:+.4f}" for n, v in zip(yao_names, y_res)))

    print("\n=== 3. Adjacent local coefficients d_loc = (P_j - P_i)/(x_i - x_j) ===")
    sig_s1 = np.asarray([rome_sigma(T, *SCENARIOS["S1"]) for T in T_arr])
    sig_s2 = np.asarray([rome_sigma(T, *SCENARIOS["S2"]) for T in T_arr])
    for i in range(len(names) - 1):
        dx = x_arr[i] - x_arr[i + 1]
        dloc = (p_arr[i + 1] - p_arr[i]) / dx
        sd1 = math.sqrt(sig_s1[i] ** 2 + sig_s1[i + 1] ** 2) / dx
        sd2 = math.sqrt(sig_s2[i] ** 2 + sig_s2[i + 1] ** 2) / dx
        print(f"  {names[i]}{names[i+1]}: {dloc:.2f} (+-1sd S1={sd1:.2f}, S2={sd2:.2f})")
    for i in range(len(yao_names) - 1):
        dx = yao_x[i] - yao_x[i + 1]
        dloc = (yao_p[i + 1] - yao_p[i]) / dx
        sd_file = math.sqrt(yao_sfile[i] ** 2 + yao_sfile[i + 1] ** 2) / dx
        sd_full = math.sqrt(yao_sig[i] ** 2 + yao_sig[i + 1] ** 2) / dx
        print(
            f"  {yao_names[i]}-{yao_names[i+1]}: {dloc:.2f} "
            f"(+-1sd file_s={sd_file:.2f}, with_0.004={sd_full:.2f})"
        )

    print("\n=== 4. Hold-out F, G (unweighted OLS) ===")
    for label, tr_idx in [("B-E", slice(0, 4)), ("C-E", slice(1, 4))]:
        xt, pt, lt = x_arr[tr_idx], p_arr[tr_idx], np.log(re_arr[tr_idx])
        xfg, pfg, lfg = x_arr[4:], p_arr[4:], np.log(re_arr[4:])
        print(f"\n  Train [{label}]:")

        def report_ho(mname, params_str, tr_res, pred_fg):
            tr_rms = float(np.sqrt(np.mean(tr_res**2)))
            err_fg = pfg - pred_fg
            mae = float(np.mean(np.abs(err_fg)))
            print(
                f"    {mname:18s} {params_str:20s} tr-rms={tr_rms:.4f} "
                f"F={pred_fg[0]:.4f} G={pred_fg[1]:.4f} "
                f"obs-pred F={err_fg[0]:+.4f} G={err_fg[1]:+.4f} MAE={mae:.4f}"
            )
            if mname == "(a1) Pinf free" and label == "B-E":
                print(
                    "      B-E residuals (a1):",
                    " ".join(f"{names[k]} {r:+.4f}" for k, r in enumerate(tr_res)),
                )
                print(
                    f"      F/sig_S2={err_fg[0]/sig_s2[4]:.3f}, "
                    f"G/sig_S2={err_fg[1]/sig_s2[5]:.3f}"
                )

        report_ho("zero-param CS21", "11.5000, 19.32000", pt - (11.5 - 19.32 * xt), 11.5 - 19.32 * xfg)
        pinf_a1 = float(np.mean(pt + 19.32 * xt))
        report_ho("(a1) Pinf free", f"{pinf_a1:.4f}, 19.32000", pt - (pinf_a1 - 19.32 * xt), pinf_a1 - 19.32 * xfg)
        gam_a2 = float(np.sum((11.5 - pt) * xt) / np.sum(xt**2))
        report_ho("(a2) gam free", f"11.5000, {gam_a2:.5f}", pt - (11.5 - gam_a2 * xt), 11.5 - gam_a2 * xfg)
        beta_b, *_ = np.linalg.lstsq(np.column_stack([np.ones_like(xt), -xt]), pt, rcond=None)
        report_ho("(b) both free", f"{beta_b[0]:.4f}, {beta_b[1]:.5f}", pt - (beta_b[0] - beta_b[1] * xt), beta_b[0] - beta_b[1] * xfg)
        beta_l, *_ = np.linalg.lstsq(np.column_stack([np.ones_like(lt), lt]), pt, rcond=None)
        report_ho("log baseline", f"{beta_l[0]:.4f}, {beta_l[1]:.5f}", pt - (beta_l[0] + beta_l[1] * lt), beta_l[0] + beta_l[1] * lfg)

    print("\n=== 5. Weighted fits ===")
    for label, sl in [("BCDEFG", slice(0, 6)), ("CDEFG", slice(1, 6)), ("DEFG", slice(2, 6))]:
        xs, ps, Ts = x_arr[sl], p_arr[sl], T_arr[sl]
        for sname, (s, e) in SCENARIOS.items():
            sig = np.asarray([rome_sigma(T, s, e) for T in Ts])
            beta, se, chi2_f, df_f, _, _ = wls_fit_linear(np.column_stack([np.ones_like(xs), -xs]), ps, sig)
            pinf_g, se_pg, chi2_g, df_g, p_g, _ = wls_fixed_gamma(xs, ps, sig, 19.32)
            dchi2 = chi2_g - chi2_f
            p1 = float(stats.chi2.sf(dchi2, 1))
            print(
                f"  {label:6s} {sname:3s}: free gam={beta[1]:.2f}+-{se[1]:.2f} (z={(19.32-beta[1])/se[1]:+.2f}) "
                f"Pinf={beta[0]:.3f}+-{se[0]:.3f} chi2={chi2_f:.2f}/{df_f} | "
                f"gam=19.32: Pinf={pinf_g:.3f}+-{se_pg:.3f} chi2={chi2_g:.2f}/{df_g} "
                f"(p={p_g:.3g}, dchi2={dchi2:.2f}, p1={p1:.3g})"
            )

    by, sey, c2y, dfy, _, _ = wls_fit_linear(np.column_stack([np.ones(3), -yao_x[1:]]), yao_p[1:], yao_sig[1:])
    pyinf, se_py, c2yg, dfyg, pyg, _ = wls_fixed_gamma(yao_x[1:], yao_p[1:], yao_sig[1:], 19.32)
    print(
        f"  Y998-Y5197 (with 0.004): free gam={by[1]:.2f}+-{sey[1]:.2f} "
        f"Pinf={by[0]:.3f}+-{sey[0]:.3f} chi2={c2y:.2f}/{dfy} | "
        f"gam=19.32: Pinf={pyinf:.3f}+-{se_py:.3f} chi2={c2yg:.2f}/{dfyg} (p={pyg:.3g})"
    )

    for sname, (s, e) in SCENARIOS.items():
        sig_r = np.asarray([rome_sigma(T, s, e) for T in T_arr[1:]])
        sig_j = np.concatenate([sig_r, yao_sig[1:]])
        p_j = np.concatenate([p_arr[1:], yao_p[1:]])
        x_j = np.concatenate([x_arr[1:], yao_x[1:]])
        X_j = np.column_stack([
            np.concatenate([np.ones(5), np.zeros(3)]),
            np.concatenate([np.zeros(5), np.ones(3)]),
            -x_j,
        ])
        bj, sej, c2j, dfj, _, _ = wls_fit_linear(X_j, p_j, sig_j)
        pr_g, _, c2r_g, _, _, _ = wls_fixed_gamma(x_arr[1:], p_arr[1:], sig_r, 19.32)
        c2jg = c2r_g + c2yg
        pjg = float(stats.chi2.sf(c2jg, 6))
        print(
            f"  C-G+Y998-Y5197 {sname:3s}: free gam={bj[2]:.2f}+-{sej[2]:.2f} "
            f"(z={(19.32-bj[2])/sej[2]:+.2f}) chi2={c2j:.2f}/{dfj} | "
            f"gam=19.32: PinfR={pr_g:.3f} PinfY={pyinf:.3f} chi2={c2jg:.2f}/6 (p={pjg:.3g})"
        )

    for sname in ["S1", "S2"]:
        s, e = SCENARIOS[sname]
        sig_r = np.asarray([rome_sigma(T, s, e) for T in T_arr[1:]])
        sig_j = np.concatenate([sig_r, yao_sig[1:]])
        p_j = np.concatenate([p_arr[1:], yao_p[1:]])
        x_j = np.concatenate([x_arr[1:], yao_x[1:]])
        bsh, sesh, c2sh, dfsh, psh, _ = wls_fit_linear(np.column_stack([np.ones(8), -x_j]), p_j, sig_j)
        psh_g, _, c2sh_g, dfsh_g, psh_gp, _ = wls_fixed_gamma(x_j, p_j, sig_j, 19.32)
        print(
            f"  [EXTRA] SHARED intercept C-G+Y998-Y5197 {sname}: "
            f"free gam={bsh[1]:.2f}+-{sesh[1]:.2f} Pinf={bsh[0]:.3f} chi2={c2sh:.2f}/{dfsh} (p={psh:.3g}) | "
            f"gam=19.32: Pinf={psh_g:.3f} chi2={c2sh_g:.2f}/{dfsh_g} (p={psh_gp:.3g})"
        )

    for sname in ["S1", "S2"]:
        s, e = SCENARIOS[sname]
        sig_r = np.asarray([rome_sigma(T, s, e) for T in T_arr[1:]])
        sig_j = np.concatenate([sig_r, yao_sig[2:]])
        p_j = np.concatenate([p_arr[1:], yao_p[2:]])
        x_j = np.concatenate([x_arr[1:], yao_x[2:]])
        X_j = np.column_stack([
            np.concatenate([np.ones(5), np.zeros(2)]),
            np.concatenate([np.zeros(5), np.ones(2)]),
            -x_j,
        ])
        bj, sej, c2j, dfj, _, _ = wls_fit_linear(X_j, p_j, sig_j)
        print(
            f"  C-G+Y2001-Y5197 {sname}: free gam={bj[2]:.2f}+-{sej[2]:.2f} "
            f"(z={(19.32-bj[2])/sej[2]:+.2f}) chi2={c2j:.2f}/{dfj}"
        )

    print("\n=== 5b. Next case (gam=19.32, Pinf from C-G S2) ===")
    pinf_cg_s2, se_cg_s2, *_ = wls_fixed_gamma(x_arr[1:], p_arr[1:], sig_s2[1:], 19.32)
    fit_g = pinf_cg_s2 - 19.32 * x_arr[5]
    print(f"  Pinf_C-G_S2 = {pinf_cg_s2:.6f} +- {se_cg_s2:.6f}, curve at G = {fit_g:.6f}")
    for re_new in [20000.0, 24000.0]:
        xn = re_new ** (-0.25)
        pn = pinf_cg_s2 - 19.32 * xn
        pz = 11.5 - 19.32 * xn
        print(
            f"  Re={re_new:.0f}: {pn:.4f} +- {se_cg_s2:.4f}; zero-param={pz:.4f}; "
            f"inc_from_fitG={pn-fit_g:.4f}; inc_from_obsG={pn-p_arr[5]:.4f}"
        )

    print("\n=== 6. Controls ===")
    p_syn = 11.5 - 19.32 * x_arr
    b_syn, *_ = np.linalg.lstsq(np.column_stack([np.ones_like(x_arr), -x_arr]), p_syn, rcond=None)
    pinf_syn_a1 = float(np.mean(p_syn[:4] + 19.32 * x_arr[:4]))
    print(f"  synthetic 2-param: Pinf={b_syn[0]:.12f} gam={b_syn[1]:.12f}; (a1) B-E: Pinf={pinf_syn_a1:.12f}")
    pred_d = 11.5 - 19.32 * ((2.0 * re_arr) ** (-0.25))
    res_d = p_arr - pred_d
    shift = pred_d - (11.5 - 19.32 * x_arr)
    print("  2*Re obs-pred:", " ".join(f"{n} {v:+.4f}" for n, v in zip(names, res_d)), f"rms C-G={np.sqrt(np.mean(res_d[1:]**2)):.4f}")
    print(f"  shift range: {shift.min():.4f}..{shift.max():.4f}")
    print("  peak y+:", " ".join(f"{n} {v:.3f}" for n, v in zip(names, yp_arr)))
    print("  y_p^2/4:", " ".join(f"{n} {v**2/4:.1f}" for n, v in zip(names, yp_arr)))

    print("\n=== 6b. CS21 eq. (5.8) wall dissipation D_w ===")
    for k, name in enumerate(names):
        y, v = raw_profiles[name]
        for cut in (0.5, 1.0):
            m = y <= cut
            yy = y[m]
            coeff, *_ = np.linalg.lstsq(np.column_stack([np.ones_like(yy), yy]), v[m] / (yy**2), rcond=None)
            if cut == 0.5:
                D05, n05 = float(coeff[0]), int(np.sum(m))
            else:
                D10, n10 = float(coeff[0]), int(np.sum(m))
        d_ch = 0.25 - 0.42 * x_arr[k]
        d_pipe = 0.25 - 0.45 * x_arr[k]
        pred58 = (yp_arr[k] ** 2 / 4.0) * D05
        alpha_eff = p_arr[k] / D05
        print(
            f"  {name}: D05={D05:.5f}(n={n05}) D10={D10:.5f}(n={n10}, d={(D10/D05-1)*100:+.2f}%) "
            f"ch={d_ch:.5f}({(D05/d_ch-1)*100:+.2f}%) pipe45={d_pipe:.5f}({(D05/d_pipe-1)*100:+.2f}%) "
            f"(5.8)={pred58:.3f} obs/pred={p_arr[k]/pred58:.4f} "
            f"Dneed={p_arr[k]/(yp_arr[k]**2/4):.5f} ypneed={math.sqrt(4*p_arr[k]/D05):.3f} "
            f"alpha_eff={alpha_eff:.2f}"
        )


if __name__ == "__main__":
    main()
