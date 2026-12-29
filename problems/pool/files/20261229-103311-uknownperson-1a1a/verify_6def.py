"""Standalone verification script for 20261226-095708-gavinnull-6def.

Usage:
    python verify_6def.py

Pure Python standard library verification of the 1D wave equation explicit
central-difference scheme from Pesic et al. (2026), Mathematics 14, 3124
(doi:10.3390/math14173124), Section 3 (Eqs. 22, 24, 29, 33, 36, 37, 45, 47, 52,
62, and Table 1).
"""
import math

L = 10.0          # m
C = 5000.0        # m/s
U0 = 1.0
T_REF = 8.0e-4    # s
N = 20
DX = L / N        # 0.5 m
K1 = math.pi / L  # pi/10 m^-1
OMEGA1 = C * K1   # 500*pi rad/s


def advance_fd(r, T=T_REF):
    dt = r * DX / C
    n_steps = round(T / dt)
    assert abs(n_steps * dt - T) < 1e-14, f"T={T} not exact multiple of dt={dt}"
    r2 = r * r
    u_prev = [U0 * math.sin(math.pi * i / N) for i in range(N + 1)]
    # Eq. (29): zero initial velocity -> u^1_i = u^0_i + 0.5 * r^2 * (u^0_{i-1} - 2 u^0_i + u^0_{i+1})
    u_curr = [0.0] * (N + 1)
    for i in range(1, N):
        u_curr[i] = u_prev[i] + 0.5 * r2 * (u_prev[i - 1] - 2.0 * u_prev[i] + u_prev[i + 1])
    for _ in range(1, n_steps):
        u_next = [0.0] * (N + 1)
        for i in range(1, N):
            u_next[i] = 2.0 * u_curr[i] - u_prev[i] + r2 * (u_curr[i - 1] - 2.0 * u_curr[i] + u_curr[i + 1])
        u_prev, u_curr = u_curr, u_next
    mid = u_curr[N // 2]
    u_exact = U0 * math.cos(OMEGA1 * T)
    return n_steps, dt, mid, abs(mid - u_exact), math.acos(max(-1.0, min(1.0, mid / U0)))


def closed_form(r, T=T_REF):
    dt = r * DX / C
    n_steps = T / dt
    s = r * math.sin(math.pi / (2.0 * N))
    # Two equivalent forms: arccos(1 - 2*s^2) and 2*arcsin(s)
    theta_acos = math.acos(1.0 - 2.0 * s * s)
    theta_asin = 2.0 * math.asin(s)
    omega_n = theta_asin / dt
    theta_an = OMEGA1 * dt
    return n_steps * theta_acos, n_steps * theta_asin, omega_n, theta_an - theta_asin


def main():
    phi_exact = OMEGA1 * T_REF  # 0.4*pi
    print(f"N={N}, dx={DX} m, k={K1:.10f} m^-1, k*dx={K1*DX:.10f}, omega1*T={phi_exact:.12f} rad")
    print(f"Exact midpoint u(L/2, T) = {U0 * math.cos(phi_exact):.10f}")

    print("\n=== MAIN TABLE (T = 8e-4 s) ===")
    print(f"{'r':>6} {'dt [s]':>11} {'n':>4} {'u_mid':>12} {'E20':>13} {'dphi_fd':>15} {'dphi_acos':>15} {'dphi_asin':>15} {'step_lag':>13}")
    lags = {}
    e20s = {}
    slags = {}
    for r in (1.0, 0.5, 0.25, 0.125):
        n_steps, dt, mid, e20, phi_fd = advance_fd(r, T_REF)
        phi_acos, phi_asin, omega_n, step_lag = closed_form(r, T_REF)
        dphi_fd = phi_fd - phi_exact
        dphi_acos = phi_acos - phi_exact
        dphi_asin = phi_asin - phi_exact
        lags[r] = dphi_asin
        e20s[r] = e20
        slags[r] = step_lag
        print(f"{r:6.3f} {dt:11.3e} {n_steps:4d} {mid:12.8f} {e20:13.6e} {dphi_fd:15.8e} {dphi_acos:15.8e} {dphi_asin:15.8e} {step_lag:13.6e}")

    # Semi-discrete limit r -> 0 (Eq. 62)
    omega_sd = (2.0 * C / DX) * math.sin(math.pi / (2.0 * N))
    dphi_0 = (omega_sd - OMEGA1) * T_REF
    print(f"{'->0':>6} {'-':>11} {'-':>4} {math.cos(omega_sd*T_REF):12.8f} {abs(math.cos(omega_sd*T_REF)-math.cos(phi_exact)):13.6e} {'-':>15} {'-':>15} {dphi_0:15.8e} {'-':>13}")

    pct_025 = 100.0 * (abs(lags[0.25]) / abs(lags[0.5]) - 1.0)
    pct_0 = 100.0 * (abs(dphi_0) / abs(lags[0.5]) - 1.0)
    pct_e20 = 100.0 * (e20s[0.25] / e20s[0.5] - 1.0)
    pct_step = 100.0 * (slags[0.25] / slags[0.5] - 1.0)
    print("\n=== PERCENTAGE CHANGES (r=0.25 vs r=0.5) ===")
    print(f"Accumulated phase lag |dphi| (0.25 vs 0.5): +{pct_025:.6f}% (rounds to 2 dp: +{pct_025:.2f}%)")
    print(f"Accumulated phase lag |dphi| (->0 vs 0.5):  +{pct_0:.6f}% (rounds to 2 dp: +{pct_0:.2f}%)")
    print(f"Midpoint error E20 (0.25 vs 0.5):           +{pct_e20:.4f}%")
    print(f"Per-step phase lag (theta_an - theta_N):    {pct_step:+.4f}%")

    # First-order dispersion estimate
    print(f"Leading-order O((k*dx)^2) estimate: 0.25 vs 0.5 = +{(0.9375/0.75 - 1)*100:.2f}%, ->0 vs 0.5 = +{(1.0/0.75 - 1)*100:.2f}%")

    # Time invariance check
    print("\n=== TIME INVARIANCE CHECK ===")
    for T in (4.0e-4, 8.0e-4, 4.0e-3):
        _, _, om_05, _ = closed_form(0.5, T)
        _, _, om_25, _ = closed_form(0.25, T)
        p = 100.0 * (abs(om_25 - OMEGA1) / abs(om_05 - OMEGA1) - 1.0)
        print(f"  T={T:.1e} s: pct_worse = +{p:.6f}%")

    # Monotonicity check for r in [0.01, 1.00] step 0.01
    prev_lag = float("inf")
    strict = True
    for i in range(1, 101):
        r = i / 100.0
        _, _, om_n, _ = closed_form(r, T_REF)
        lag = OMEGA1 - om_n
        if not (lag < prev_lag):
            strict = False
        prev_lag = lag
    print(f"Frequency lag strictly decreasing on r in [0.01, 1.00] (step 0.01): {strict}")

    # Numerical precision difference acos vs asin at r=0.125
    pa, ps, _, _ = closed_form(0.125, T_REF)
    print(f"r=0.125 |n*theta_acos - n*theta_asin| = {abs(pa - ps):.3e} rad")


if __name__ == "__main__":
    main()
