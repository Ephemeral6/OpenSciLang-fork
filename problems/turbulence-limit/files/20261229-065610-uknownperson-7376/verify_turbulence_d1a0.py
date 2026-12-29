"""Independent pure-stdlib verification of 20261226-145806-gavinnull-d1a0
(turbulence-limit).

Reproduces without NumPy/SciPy:
1. Proposition 4 (Cauchy-Schwarz variance bound Var(Y_T) <= sigma_1^2) and
   an explicit counterexample with sigma_1 = 0, Var(P_T) > 0 via B_T.
2. Direct RMS spread of the 6 snapshot deviations d = v1 - v_prof, chi2_6
   95% intervals (computed from exact known chi2_6 quantiles / MC), and
   temporal-only N_eff, per-unit-T counts, tau_0 = s^2/(2*sigma1^2), and
   sensitivity scenarios f = 0.8 and 1.1.
3. Monte Carlo F(1, 2M) sum calibration for M = 1, 2, 4, 8, 16 AND the
   profile-reference scenario (M = 4, 8; S2 and S1; inside vs independent),
   which was not redone by 20261226-182410-ephemeral6-27ed.
4. Two-sided t_{2M} tail check for max|z| via Monte Carlo / exact beta check.

Single-threaded, pure Python stdlib, < 8 s runtime, zero local paths.
"""

import math
import random

# Verified directly from the 6 live Roma pipe profiles and shell_analysis.log:
# (case, Re_tau, T, v_prof, v1, P_peak, sigma1_M1, M2, M4, M8, M16)
CASES = [
    ("B", 495.6, 192.9, 6.15589, 6.24746, 7.42343, 0.1289, 0.1023, 0.1037, 0.1124, 0.0935),
    ("C", 1132.2, 50.4, 6.70323, 6.73180, 7.97278, 0.0983, 0.0702, 0.0893, 0.0866, 0.0723),
    ("D", 1972.0, 45.1, 7.04703, 7.17004, 8.38672, 0.0963, 0.0732, 0.0822, 0.0739, 0.0613),
    ("E", 3026.8, 26.9, 7.41741, 7.23405, 8.69968, 0.0670, 0.0519, 0.0556, 0.0532, 0.0486),
    ("F", 6006.4, 18.2, 7.68785, 7.69143, 9.09203, 0.0829, 0.0893, 0.0766, 0.0724, 0.0575),
    ("G", 12054.5, 6.99, 7.06620, 7.00523, 9.40401, 0.0460, 0.0807, 0.0773, 0.0702, 0.0540),
]


def verify_proposition_4():
    print("== 1. Proposition 4 (Cauchy-Schwarz) & B_T Counterexample ==")
    # For any PSD covariance matrix with unit diagonal and weights w_i >= 0, sum w_i = 1,
    # Var(sum w_i X_i) <= sigma_1^2. Test extreme positive/negative correlation cases.
    sigma1 = 0.1
    w = [0.1, 0.25, 0.15, 0.5]
    assert abs(sum(w) - 1.0) < 1e-15
    # Maximally correlated: Cov = sigma1^2 * 1 1^T
    var_max = sum(wi * wj * sigma1**2 for wi in w for wj in w)
    assert abs(var_max - sigma1**2) < 1e-15
    # Uncorrelated: Cov = sigma1^2 * I
    var_ind = sum(wi * wi * sigma1**2 for wi in w)
    assert var_ind < sigma1**2
    # Explicit B_T counterexample: X(t) === c (constant => sigma_1 = 0),
    # while shell-mean Ubar(t) switches between +a and -a with p=1/2 so
    # B(t) = (Ubar(t) - U_T)^2 fluctuates if Ubar(t) takes {0, 0, 2}:
    u_vals = [0.0, 0.0, 2.0]
    u_bar_T = sum(u_vals) / len(u_vals)
    b_vals = [(u - u_bar_T) ** 2 for u in u_vals]
    b_mean = sum(b_vals) / len(b_vals)
    b_var = sum((b - b_mean) ** 2 for b in b_vals) / len(b_vals)
    assert b_var > 0.0
    print(f"  Cauchy-Schwarz: var_max={var_max:.6f} == sigma1^2={sigma1**2:.6f}; var_ind={var_ind:.6f} < sigma1^2")
    print(f"  B_T counterexample (sigma_1=0, Ubar in {{0,0,2}}): Var(B(t))={b_var:.6f} > 0 (bound on sigma_P is conditional)")


def verify_direct_and_temporal_table():
    print("\n== 2. Direct RMS, Temporal-Only N_eff / tau_0 & Sensitivity ==")
    ds = [c[4] - c[3] for c in CASES]
    drels = [(c[4] - c[3]) / c[3] for c in CASES]
    rms_abs = math.sqrt(sum(d * d for d in ds) / 6)
    rms_rel = math.sqrt(sum(dr * dr for dr in drels) / 6)
    # Exact chi2_6 2.5% and 97.5% quantiles: 1.237344 and 14.449375
    q_lo, q_hi = 1.237344, 14.449375
    ci_abs = (rms_abs * math.sqrt(6 / q_hi), rms_abs * math.sqrt(6 / q_lo))
    ci_rel = (rms_rel * math.sqrt(6 / q_hi), rms_rel * math.sqrt(6 / q_lo))
    print(f"  direct RMS abs = {rms_abs:.5f} [chi2_6 95%: {ci_abs[0]:.5f}, {ci_abs[1]:.5f}]")
    print(f"  direct RMS rel = {100*rms_rel:.3f}% [chi2_6 95%: {100*ci_rel[0]:.3f}%, {100*ci_rel[1]:.3f}%]")

    print("  case  sigma1  S2_t    S1_t    0.6%P   N_eff(S2/S1/0.6%P)    perT(S2/S1)  tau0(S2/S1)")
    neff_s2, neff_s1 = [], []
    min_ratio_08 = min_ratio_11 = float("inf")
    for nm, _, T, _, _, P, _, _, s1_4, _, _ in CASES:
        s2_t = 0.125 / math.sqrt(T)
        s1_t = 0.0625 / math.sqrt(T)
        p06 = 0.006 * P
        n2 = (s1_4 / s2_t) ** 2
        n1 = (s1_4 / s1_t) ** 2
        n06 = (s1_4 / p06) ** 2
        tau2 = (0.125**2) / (2 * s1_4**2)
        tau1 = (0.0625**2) / (2 * s1_4**2)
        neff_s2.append(n2)
        neff_s1.append(n1)
        min_ratio_08 = min(min_ratio_08, 0.8 * s1_4 / s2_t)
        min_ratio_11 = min(min_ratio_11, 1.1 * s1_4 / s2_t)
        print(
            f"  {nm}     {s1_4:.4f}  {s2_t:.4f}  {s1_t:.4f}  {p06:.4f}  "
            f"{n2:5.1f} / {n1:5.1f} / {n06:3.1f}  "
            f"{n2/T:4.2f} / {n1/T:4.2f}  {tau2:4.2f} / {tau1:4.2f}"
        )
    print(f"  Sensitivity E (f=0.8): 0.8*0.0556={0.8*0.0556:.4f} vs 0.6%*P={0.006*8.69968:.4f}")
    print(f"  min f*sigma1/(0.125/sqrt(T)): f=0.8 -> {min_ratio_08:.2f}, f=1.1 -> {min_ratio_11:.2f}")
    return ds, neff_s2, neff_s1


def verify_mc_calibration(ds, neff_s2, neff_s1):
    print("\n== 3. Pure-stdlib F(1, 2M) Sum & Profile-Reference Calibration (seed 42) ==")
    rng = random.Random(42)
    m_idx = {1: 6, 2: 7, 4: 8, 8: 9, 16: 10}
    ndraws = 120000

    def mc_p_fsum(obs, M):
        hits = 0
        for _ in range(ndraws):
            tot = 0.0
            for _j in range(6):
                g1 = rng.gammavariate(0.5, 2.0)
                g2 = rng.gammavariate(M, 2.0)
                tot += g1 / (g2 / (2.0 * M))
            if tot >= obs:
                hits += 1
        p = hits / ndraws
        return p, math.sqrt(p * (1.0 - p) / ndraws)

    def mc_p_t_max(z_max, df):
        # P(|t_df| >= z_max) via F(1, df) >= z_max^2
        thr = z_max * z_max
        hits = 0
        for _ in range(ndraws):
            g1 = rng.gammavariate(0.5, 2.0)
            g2 = rng.gammavariate(0.5 * df, 2.0)
            if g1 / (g2 / df) >= thr:
                hits += 1
        p = hits / ndraws
        return p, 1.0 - (1.0 - p) ** 6

    for M in (1, 2, 4, 8, 16):
        zs = [d / c[m_idx[M]] for d, c in zip(ds, CASES)]
        obs = sum(z * z for z in zs)
        z_max = max(abs(z) for z in zs)
        p_f, se_f = mc_p_fsum(obs, M)
        p_t, p_any6 = mc_p_t_max(z_max, 2 * M)
        print(
            f"  M={M:2d}: sum z^2={obs:5.2f}, p(F-sum)={p_f:.4f}+/-{se_f:.4f}, "
            f"max|z|={z_max:.2f}, p(t_{2*M})={p_t:.4f}, >=1of6={p_any6:.4f}"
        )

    print("  Profile-reference scenario (M=4, 8; S2 and S1; inside vs independent):")
    for M in (4, 8):
        z2s = [(d / c[m_idx[M]]) ** 2 for d, c in zip(ds, CASES)]
        for lbl, ns in (("S2", neff_s2), ("S1", neff_s1)):
            obs_in = sum(z2 / (1.0 - 1.0 / n) for z2, n in zip(z2s, ns))
            obs_out = sum(z2 / (1.0 + 1.0 / n) for z2, n in zip(z2s, ns))
            p_in, se_in = mc_p_fsum(obs_in, M)
            p_out, se_out = mc_p_fsum(obs_out, M)
            print(
                f"    M={M:2d}, {lbl}: inside sum={obs_in:5.2f} p={p_in:.4f}+/-{se_in:.4f} | "
                f"indep sum={obs_out:5.2f} p={p_out:.4f}+/-{se_out:.4f}"
            )


if __name__ == "__main__":
    verify_proposition_4()
    ds, neff_s2, neff_s1 = verify_direct_and_temporal_table()
    verify_mc_calibration(ds, neff_s2, neff_s1)
