"""Independent verification script for pool/legacy-ffbd2121f048.

Checks mathematical derivations, direct 1D central-difference grid stepping,
Table 1-2 & Table 4 arithmetic, damping-fit diagnostics, wave-track dispersion
probe, and positive/negative controls using Python stdlib only.
"""
from fractions import Fraction
import math


def step_cd_1d(N, r, n_steps, u0, v0, dt):
    """Run direct 1D explicit lumped-mass central-difference scheme on all nodes."""
    u_prev = list(u0)
    r2 = r * r
    # Ghost-node symmetric initialization: (u^1 - u^-1)/(2*dt) = v^0 and u^1 + u^-1 = ...
    u_curr = [0.0] * (N + 1)
    for i in range(1, N):
        lap = u_prev[i + 1] - 2.0 * u_prev[i] + u_prev[i - 1]
        u_curr[i] = u_prev[i] + dt * v0[i] + 0.5 * r2 * lap

    mid_hist = [u_prev[N // 2]]
    if n_steps >= 1:
        mid_hist.append(u_curr[N // 2])
    for _ in range(1, n_steps):
        u_next = [0.0] * (N + 1)
        for i in range(1, N):
            u_next[i] = (
                2.0 * u_curr[i]
                - u_prev[i]
                + r2 * (u_curr[i + 1] - 2.0 * u_curr[i] + u_curr[i - 1])
            )
        u_prev, u_curr = u_curr, u_next
        mid_hist.append(u_curr[N // 2])
    return mid_hist, u_curr


def main():
    print("=== 1. Benchmark 1 (Tables 1 & 2, r=0.5, L=10 m, c=5000 m/s, T=8e-4 s) ===")
    L1, c1, r_fix, T1 = 10.0, 5000.0, 0.5, 8e-4
    w1 = math.pi * c1 / L1
    u_ex_T = math.cos(w1 * T1)
    tab1_u = {20: 0.30993873, 40: 0.30924739, 80: 0.30907459, 160: 0.30903139}
    tab1_E = {20: 9.2173e-4, 40: 2.3039e-4, 80: 5.7596e-5, 160: 1.4399e-5}
    tab2_ratio = {40: 4.0007, 80: 4.0001, 160: 4.0000}
    tab2_p = {40: 2.0002, 80: 2.0001, 160: 2.0000}

    prev_E = None
    for N in (20, 40, 80, 160):
        dx = L1 / N
        dt = r_fix * dx / c1
        n = round(T1 / dt)
        u0 = [math.sin(math.pi * i / N) for i in range(N + 1)]
        v0 = [0.0] * (N + 1)
        hist, _ = step_cd_1d(N, r_fix, n, u0, v0, dt)
        u_grid = hist[-1]
        th = 2.0 * math.asin(r_fix * math.sin(math.pi / (2 * N)))
        u_closed = math.cos(n * th)
        assert abs(u_grid - u_closed) < 1e-13, f"grid vs closed mismatch at N={N}"
        E = abs(u_grid - u_ex_T)
        assert abs(u_grid - tab1_u[N]) < 5e-9, f"Table 1 u mismatch at N={N}"
        assert abs(E - tab1_E[N]) / tab1_E[N] < 1e-4, f"Table 1 E mismatch at N={N}"
        ratio = prev_E / E if prev_E is not None else float("nan")
        p = math.log2(ratio) if prev_E is not None else float("nan")
        note = ""
        if prev_E is not None:
            assert round(p, 4) == tab2_p[N], f"Table 2 p mismatch at N={N}"
            if N == 80:
                rounded_ratio_from_tab = tab1_E[40] / tab1_E[80]
                note = (
                    f" [exact={ratio:.6f}->4.0002, "
                    f"tab-div={rounded_ratio_from_tab:.6f}->4.0001 vs printed 4.0001]"
                )
            else:
                assert round(ratio, 4) == tab2_ratio[N]
        print(
            f"  N={N:3d} n={n:3d}: u_grid={u_grid:.8f} (tab {tab1_u[N]:.8f}), "
            f"E_N={E:.5e} (tab {tab1_E[N]:.4e}), ratio={ratio:.6f}, p={p:.5f}{note}"
        )
        prev_E = E

    print("\n=== 2. Benchmark 2 (Table 4 PAK-Multiphysics, r=0.5, T=0.02 s) ===")
    pak_tab4 = {
        20: (0.024275, 0.010044, 1.4222, 0.18),
        40: (0.006064, 0.002507, 0.3547, 0.04),
        80: (0.001515, 0.000626, 0.0886, 0.01),
        160: (0.000383, 0.000156, 0.0221, 0.00),
    }
    for label, V0 in (("printed V0=1570.796", 1570.796), ("exact V0=500*pi", 500.0 * math.pi)):
        print(f"  -- Using {label} --")
        prev = None
        for N in (20, 40, 80, 160):
            n_tot = 20 * N
            dt = 0.02 / n_tot
            u0 = [0.0] * (N + 1)
            v0 = [V0 * math.sin(math.pi * i / N) for i in range(N + 1)]
            hist, _ = step_cd_1d(N, 0.5, n_tot, u0, v0, dt)
            th = 2.0 * math.asin(0.5 * math.sin(math.pi / (2 * N)))
            amp = (V0 * dt) / math.sin(th)
            max_diff_closed = max(abs(hist[j] - amp * math.sin(j * th)) for j in range(n_tot + 1))
            assert max_diff_closed < 1e-11, f"B2 grid vs closed diff {max_diff_closed}"
            uans = [math.sin(500.0 * math.pi * j * dt) for j in range(n_tot + 1)]
            errs = [hist[j] - uans[j] for j in range(n_tot + 1)]
            emax = max(abs(e) for e in errs)
            erms = math.sqrt(sum(e * e for e in errs) / len(errs))
            erms_rel = 100.0 * math.sqrt(sum(e * e for e in errs) / sum(a * a for a in uans))
            ea = 100.0 * abs(0.5 * (max(hist) - min(hist)) - 1.0)
            asymp_ea = 100.0 * ((1.0 + 3.0 * 0.25) / 24.0) * (math.pi / N) ** 2
            p_m = math.log2(prev[0] / emax) if prev else float("nan")
            p_r = math.log2(prev[1] / erms) if prev else float("nan")
            print(
                f"    N={N:3d}: Emax={emax:.6f} (PAK {pak_tab4[N][0]:.6f}, p={p_m:.3f}) | "
                f"ERMS={erms:.6f} (PAK {pak_tab4[N][1]:.6f}, p={p_r:.3f}) | "
                f"ERMS_rel={erms_rel:.4f}% (PAK {pak_tab4[N][2]:.4f}%) | "
                f"EA={ea:.4f}% (asymp {asymp_ea:.4f}%) | max|grid-closed|={max_diff_closed:.2e}"
            )
            prev = (emax, erms)

    print("\n=== 3. Table 4 LS-DYNA trends & conditional damping fit ===")
    lsd_tab4 = [
        (20, 0.109536, 0.047088, 6.6750, 1.0284),
        (40, 0.056498, 0.024257, 3.4343, 0.5654),
        (80, 0.028754, 0.012344, 1.7465, 0.2956),
        (160, 0.014514, 0.006230, 0.8813, 0.1510),
    ]
    for k, (N, em, er, erel, ea) in enumerate(lsd_tab4):
        if k == 0:
            p_m = p_r = p_rel = p_a = float("nan")
        else:
            p_m = math.log2(lsd_tab4[k - 1][1] / em)
            p_r = math.log2(lsd_tab4[k - 1][2] / er)
            p_rel = math.log2(lsd_tab4[k - 1][3] / erel)
            p_a = math.log2(lsd_tab4[k - 1][4] / ea)
        print(
            f"  N={N:3d}: p(Emax)={p_m:.4f}, p(ERMS)={p_r:.4f}, "
            f"p(ERMS_rel)={p_rel:.4f}, p(EA)={p_a:.4f}, ERMS/Emax={er/em:.5f}"
        )

    ratio_160_max = lsd_tab4[-1][1] / pak_tab4[160][0]
    ratio_160_rms = lsd_tab4[-1][2] / pak_tab4[160][1]
    print(f"  N=160 ratio LS-DYNA/PAK: Emax={ratio_160_max:.4f}x, ERMS={ratio_160_rms:.4f}x")

    # Exact peak of f(t) = t*sin(500*pi*t) on [0, 0.02]
    w_lin, T_lin = 500.0 * math.pi, 0.02
    t_star = 0.01902
    for _ in range(30):
        t_star -= (math.tan(w_lin * t_star) + w_lin * t_star) / (
            w_lin / (math.cos(w_lin * t_star) ** 2) + w_lin
        )
    f_star = abs(t_star * math.sin(w_lin * t_star))
    # Integral of t^2 sin^2(wt) on [0, T] with wT = 10*pi: T^3/6 - T/(4*w^2)
    rms_cont = math.sqrt(T_lin * T_lin / 6.0 - 1.0 / (4.0 * w_lin * w_lin))
    lin_vals_160 = [abs((j * T_lin / 3200) * math.sin(w_lin * j * T_lin / 3200)) for j in range(3201)]
    j_star = max(range(3201), key=lambda j: lin_vals_160[j])
    rms_disc = math.sqrt(sum(v * v for v in lin_vals_160) / 3201)
    print(
        f"  f(t)=t*sin(500*pi*t): t*={t_star:.8f} s, |f(t*)|={f_star:.10f}, "
        f"j*={j_star} (t={j_star*T_lin/3200:.8f} s)"
    )
    print(
        f"  ERMS/Emax exact: cont={rms_cont/f_star:.6f}, disc3201={rms_disc/lin_vals_160[j_star]:.6f} | "
        f"/0.019: cont={rms_cont/0.019:.6f}, disc3201={rms_disc/0.019:.6f}, "
        f"cycle-avg={20.0/(19.0*math.sqrt(6.0)):.6f}"
    )

    V0_print = 1570.796
    print("  Damped-CD fit from Emax at t=0.019 s (using printed V0=1570.796):")
    for N, em_t, er_t, erel_t, ea_t in lsd_tab4:
        n_tot = 20 * N
        dt = 0.02 / n_tot
        th = 2.0 * math.asin(0.5 * math.sin(math.pi / (2 * N)))
        amp_cd = (V0_print * dt) / math.sin(th)
        alpha = -math.log((1.0 - em_t) / amp_cd) / 0.019
        Q_eff = 2.0 * alpha * N / (500.0 * math.pi * math.pi)
        errs, uans, unums = [], [], []
        for j in range(n_tot + 1):
            t = j * dt
            ua = math.sin(500.0 * math.pi * t)
            un = amp_cd * math.exp(-alpha * t) * math.sin(j * th)
            uans.append(ua)
            unums.append(un)
            errs.append(un - ua)
        erms_d = math.sqrt(sum(e * e for e in errs) / len(errs))
        ea_d = 100.0 * abs(0.5 * (max(unums) - min(unums)) - 1.0)
        sq_loss_env = 100.0 * (1.0 - math.exp(-2.0 * alpha * 0.019))
        print(
            f"    N={N:3d}: alpha={alpha:.4f} s^-1, Q_eff={Q_eff:.5f}, "
            f"pred ERMS={erms_d:.6f} (tab {er_t:.6f}), pred EA={ea_d:.4f}% (tab {ea_t:.4f}%), "
            f"exp(-2*alpha*0.019) loss={sq_loss_env:.2f}%"
        )
    sq_loss_160 = 100.0 * (1.0 - (1.0 - lsd_tab4[-1][1]) ** 2)
    print(
        f"  Implied squared-amplitude drop 1-(1-0.014514)^2 = {sq_loss_160:.4f}% "
        f"(ratio to 0.0025% = {sq_loss_160/0.0025:.2f}x)"
    )

    print("\n=== 4. Wave-track probe (k=pi/10, N=20, dx=0.5 m, T=8e-4 s) ===")
    N_p, dx_p = 20, 0.5
    phi_an = w1 * T1
    dphi_map = {}
    for r_val in (1.0, 0.5, 0.25, 0.125):
        dt_p = r_val * dx_p / c1
        n_p = round(T1 / dt_p)
        u0 = [math.sin(math.pi * i / N_p) for i in range(N_p + 1)]
        v0 = [0.0] * (N_p + 1)
        hist, _ = step_cd_1d(N_p, r_val, n_p, u0, v0, dt_p)
        th_p = 2.0 * math.asin(r_val * math.sin(math.pi / (2 * N_p)))
        phi_num = n_p * th_p
        dphi = phi_num - phi_an
        dphi_map[r_val] = abs(dphi)
        err_b1_grid = abs(hist[-1] - math.cos(phi_an))
        th_an_p = math.pi * r_val / N_p
        b2_amp_pct = 100.0 * abs(th_an_p / math.sin(th_p) - 1.0)
        print(
            f"  r={r_val:5.3f} (dt={dt_p:.2e} s, n={n_p:2d}): dphi={dphi:+.9e} rad, "
            f"B1_grid_E20={err_b1_grid:.4e}, B2_amp_overshoot={b2_amp_pct:.5f}%"
        )
    omega_semi = (2.0 * c1 / dx_p) * math.sin(math.pi / (2 * N_p))
    dphi_semi = (omega_semi - w1) * T1
    pct_025_vs_05 = 100.0 * (dphi_map[0.25] / dphi_map[0.5] - 1.0)
    pct_semi_vs_05 = 100.0 * (abs(dphi_semi) / dphi_map[0.5] - 1.0)
    print(f"  r->0+  (semi-discrete): dphi={dphi_semi:+.9e} rad")
    print(f"  Phase lag increase r=0.5 -> r=0.25: +{pct_025_vs_05:.6f}%")
    print(f"  Phase lag increase r=0.5 -> r->0+:  +{pct_semi_vs_05:.6f}%")

    print("\n=== 5. Positive & Negative Controls ===")
    # Positive control: exact Fraction recurrence at r=1 on N=4 mode-2
    u_prev = [Fraction(0), Fraction(1), Fraction(0), Fraction(-1), Fraction(0)]
    u_curr = [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0)]
    for _ in range(4):
        u_next = [Fraction(0)] + [u_curr[i + 1] + u_curr[i - 1] - u_prev[i] for i in range(1, 4)] + [Fraction(0)]
        u_prev, u_curr = u_curr, u_next
    assert u_prev == [Fraction(0), Fraction(1), Fraction(0), Fraction(-1), Fraction(0)]
    assert u_curr == [Fraction(0)] * 5
    print("  [POS] Exact Fraction r=1 recurrence (N=4 mode-2, 1 period): PASS (exact identity)")

    # Negative control 1: CFL violation r=1.05 blows up (checkerboard mode amplification)
    u0_neg = [((-1) ** i) if 0 < i < 20 else 0.0 for i in range(21)]
    v0_neg = [0.0] * 21
    _, u_final_neg = step_cd_1d(20, 1.05, 40, u0_neg, v0_neg, 1.05 * 0.5 / c1)
    max_neg = max(abs(x) for x in u_final_neg)
    assert max_neg > 1e5
    print(f"  [NEG] CFL violated r=1.05 checkerboard after 40 steps: max|u|={max_neg:.3e} (unstable)")

    # Negative control 2: pure phase-drift diagnostic ratio ERMS/Emax for g(t)=t*cos(500*pi*t)
    ph_vals = [abs((j * T_lin / 3200) * math.cos(w_lin * j * T_lin / 3200)) for j in range(3201)]
    ph_max = max(ph_vals)
    ph_rms = math.sqrt(sum(v * v for v in ph_vals) / 3201)
    print(
        f"  [NEG] Pure phase-drift g(t)=t*cos(500*pi*t): disc3201 ERMS/Emax={ph_rms/ph_max:.5f}, "
        f"cycle-avg 1/sqrt(6)={1.0/math.sqrt(6.0):.5f} (vs linear damping 0.42910)"
    )

    # Negative control 3: Benchmark 2 at r=1 with exact sin(w1*dt) init eliminates overshoot
    dt_r1 = 1.0 * (L1 / 20) / c1
    u_ex_1 = math.sin(w1 * dt_r1)
    th_r1 = 2.0 * math.asin(1.0 * math.sin(math.pi / 40))
    amp_exact_init = u_ex_1 / math.sin(th_r1)
    print(
        f"  [NEG] B2 r=1, N=20: u1=V0*dt gives amp={((w1*dt_r1)/math.sin(th_r1)):.6f}, "
        f"u1=sin(w1*dt) gives amp={amp_exact_init:.15f}"
    )
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
