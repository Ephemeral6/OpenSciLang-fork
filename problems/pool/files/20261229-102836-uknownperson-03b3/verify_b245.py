"""Standalone verification script for 20261226-084309-gavinnull-b245.

Usage:
    python verify_b245.py

Pure Python standard library recomputation of HD 80606 b projected masses,
RV-extremum spacing, eclipse/transit omega-convention check, 1-sigma Monte Carlo
spread, and e=0.6 control.
Constants: IAU 2015 Resolution B3 nominal gravitational parameters.
"""
import math
import random

# IAU 2015 B3 nominal constants
GM_SUN = 1.3271244e20      # m^3 s^-2
GM_JUP = 1.2668653e17      # m^3 s^-2
DAY_S = 86400.0

# Moutou et al. (2009), arXiv:0902.4457, Table 1
P_M = 111.436              # days
P_ERR = 0.003
E_M = 0.934
E_ERR = 0.003
OMEGA_DEG = 300.6          # deg
OMEGA_ERR = 0.4
K_M = 472.0                # m/s
K_ERR = 5.0
T0 = 2454424.857           # BJD (periastron)
TT = 2454876.27            # BJD (primary transit)
TE = 2454424.736           # HJD (secondary eclipse, Laughlin et al. 2009)
M_STAR = 0.98              # M_sun
I_DEG = 89.6               # deg

# Ananyeva et al. (2023) Table A2 row 125 / NASA Exoplanet Archive (Stassun et al. 2017)
P_A2 = 111.4367            # days
M_A2 = 4.380               # M_J
MS_A2 = 1.15               # M_sun
I_A2 = 89.29               # deg
E_STASSUN = 0.930


def rv_const_203():
    # K = (2*pi*GM_SUN/DAY_S)^(1/3) * (GM_JUP/GM_SUN) * m_J * M_s^(-2/3) * P_d^(-1/3)
    return ((2.0 * math.pi * GM_SUN / DAY_S) ** (1.0 / 3.0)) * (GM_JUP / GM_SUN)


def k_exact(m_j, m_s, p_d, e, inc_deg=90.0):
    n = 2.0 * math.pi / (p_d * DAY_S)
    gm_tot = GM_SUN * m_s + GM_JUP * m_j
    gm_p = GM_JUP * m_j
    return ((n * gm_tot) ** (1.0 / 3.0)) * (gm_p / gm_tot) * math.sin(math.radians(inc_deg)) / math.sqrt(1.0 - e * e)


def solve_m_exact(k_ms, m_s, p_d, e, inc_deg):
    lo, hi = 1e-6, 1000.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if k_exact(mid, m_s, p_d, e, inc_deg) < k_ms:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def m_approx(k_ms, m_s, p_d, e, const=203.25):
    return k_ms * math.sqrt(1.0 - e * e) * (m_s ** (2.0 / 3.0)) * (p_d ** (1.0 / 3.0)) / const


def nu_to_dt(nu_rad, e, p_d):
    # Eccentric anomaly E in (-pi, pi]
    E = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(0.5 * nu_rad), math.sqrt(1.0 + e) * math.cos(0.5 * nu_rad))
    M = E - e * math.sin(E)
    dt = (M / (2.0 * math.pi)) * p_d
    # Wrap to (-P/2, P/2]
    while dt <= -0.5 * p_d:
        dt += p_d
    while dt > 0.5 * p_d:
        dt -= p_d
    return dt


def solve_kepler(M, e):
    M = M % (2.0 * math.pi)
    # Robust initial guess for high eccentricity
    E = M if e < 0.8 else math.pi
    for _ in range(40):
        f = E - e * math.sin(E) - M
        fp = 1.0 - e * math.cos(E)
        dE = f / fp
        E -= dE
        if abs(dE) < 1e-13:
            break
    return E


def short_gap(p_d, e, omega_deg):
    w = math.radians(omega_deg)
    dt_max = nu_to_dt(-w, e, p_d)
    dt_min = nu_to_dt(math.pi - w, e, p_d)
    diff = abs(dt_max - dt_min) % p_d
    return min(diff, p_d - diff), dt_max, dt_min


def main():
    c_iau = rv_const_203()
    print(f"IAU 2015 B3 Eq.(2) constant = {c_iau:.4f} (printed 203.25, rel diff = {100.0*(c_iau-203.25)/203.25:+.4f}%)")

    print("\n=== PROJECTED MASSES (K=472 m/s, P=111.436 d, const=203.25) ===")
    m_ecc = m_approx(K_M, M_STAR, P_M, E_M)
    m_cir = m_approx(K_M, M_STAR, P_M, 0.0)
    m_115 = m_approx(K_M, MS_A2, P_M, E_M)
    m_ecc_iau = m_approx(K_M, M_STAR, P_M, E_M, c_iau)
    m_cir_iau = m_approx(K_M, M_STAR, P_M, 0.0, c_iau)
    m_ecc_ex = solve_m_exact(K_M, M_STAR, P_M, E_M, I_DEG)
    m_cir_ex = solve_m_exact(K_M, M_STAR, P_M, 0.0, I_DEG)
    print(f"Small-mass (const=203.25): e=0.934, M*=0.98 -> {m_ecc:.4f} M_J; e=0 -> {m_cir:.4f} M_J; e=0.934, M*=1.15 -> {m_115:.4f} M_J")
    print(f"Small-mass (IAU {c_iau:.3f}):  e=0.934, M*=0.98 -> {m_ecc_iau:.4f} M_J; e=0 -> {m_cir_iau:.4f} M_J")
    print(f"Exact M*+m (i=89.6 deg):   e=0.934 -> {m_ecc_ex:.4f} M_J; e=0 -> {m_cir_ex:.4f} M_J")

    print("\n=== ANANYEVA TABLE A2 ROW 125 & NASA STASSUN (2017) ===")
    k_a2_cir = M_A2 * 203.25 * (MS_A2 ** (-2.0 / 3.0)) * (P_A2 ** (-1.0 / 3.0))
    k_a2_ecc = k_a2_cir / math.sqrt(1.0 - E_M * E_M)
    k_a2_ecc_i = k_a2_ecc * math.sin(math.radians(I_A2))
    k_a2_0930 = k_a2_cir / math.sqrt(1.0 - E_STASSUN * E_STASSUN)
    k_a2_iau_ecc = k_a2_ecc * (c_iau / 203.25)
    m_from_0930 = m_approx(K_M, MS_A2, P_A2, E_STASSUN)
    m_from_0934 = m_approx(K_M, MS_A2, P_A2, E_M)
    print(f"Forward K (203.25): circ={k_a2_cir:.2f}, e=0.934={k_a2_ecc:.2f}, *sin(89.29)={k_a2_ecc_i:.2f} m/s (IAU e=0.934: {k_a2_iau_ecc:.2f})")
    print(f"Using Stassun e=0.930: forward K={k_a2_0930:.2f} m/s; inverse m sin i (K=472)={m_from_0930:.3f} M_J")
    print(f"Using Moutou  e=0.934: inverse m sin i (K=472, P=111.4367)={m_from_0934:.3f} M_J")

    print("\n=== RV EXTREMUM SPACING (ANALYTICAL vs 400k GRID) ===")
    gap_ana, dt_max, dt_min = short_gap(P_M, E_M, OMEGA_DEG)
    print(f"Analytical: dt(max)={dt_max:+.4f} d, dt(min)={dt_min:+.4f} d, short gap={gap_ana:.4f} d; circular P/2={0.5*P_M:.4f} d")
    w = math.radians(OMEGA_DEG)
    n_grid = 400000
    vmax = -1e9
    vmin = 1e9
    tmax = tmin = 0.0
    for idx in range(n_grid):
        t = (idx / n_grid) * P_M
        M = 2.0 * math.pi * (t / P_M)
        E = solve_kepler(M, E_M)
        nu = 2.0 * math.atan2(math.sqrt(1.0 + E_M) * math.sin(0.5 * E), math.sqrt(1.0 - E_M) * math.cos(0.5 * E))
        vr = K_M * (math.cos(nu + w) + E_M * math.cos(w))
        if vr > vmax:
            vmax, tmax = vr, t
        if vr < vmin:
            vmin, tmin = vr, t
    diff_g = abs(tmax - tmin) % P_M
    gap_g = min(diff_g, P_M - diff_g)
    print(f"400k Grid:  short gap={gap_g:.4f} d, semi-amplitude=0.5*(vmax-vmin)={0.5*(vmax-vmin):.4f} m/s")

    print("\n=== OMEGA CONVENTION CHECK (TRANSIT & SECONDARY ECLIPSE) ===")
    dt_sec_pred = nu_to_dt(math.radians(270.0 - OMEGA_DEG), E_M, P_M)
    dt_tra_pred = nu_to_dt(math.radians(90.0 - OMEGA_DEG), E_M, P_M)
    dt_sec_obs = TE - T0
    dt_tra_obs = (TT - T0) % P_M
    if dt_tra_obs > 0.5 * P_M:
        dt_tra_obs -= P_M
    print(f"Secondary eclipse: pred={dt_sec_pred:+.4f} d, obs(Te-T0)={dt_sec_obs:+.4f} d, diff={dt_sec_pred-dt_sec_obs:+.4f} d")
    print(f"Primary transit:   pred={dt_tra_pred:+.4f} d, obs((Tt-T0) mod P)={dt_tra_obs:+.4f} d, diff={dt_tra_pred-dt_tra_obs:+.4f} d")

    print("\n=== 1-SIGMA INDEPENDENT MONTE CARLO (20000 draws) ===")
    rng = random.Random(20261229)
    gaps = []
    for _ in range(20000):
        p = rng.gauss(P_M, P_ERR)
        e = min(max(rng.gauss(E_M, E_ERR), 1e-6), 0.99999)
        om = rng.gauss(OMEGA_DEG, OMEGA_ERR)
        gp, _, _ = short_gap(p, e, om)
        gaps.append(gp)
    gaps.sort()
    p16 = gaps[int(0.16 * len(gaps))]
    p50 = gaps[int(0.50 * len(gaps))]
    p84 = gaps[int(0.84 * len(gaps))]
    print(f"Short gap 16/50/84 pct = {p16:.3f} / {p50:.3f} / {p84:.3f} d")

    print("\n=== CONTROL CASE (e=0.6 & wrong (1-e^2) formula) ===")
    r_ok = m_approx(K_M, M_STAR, P_M, 0.6) / m_approx(K_M, M_STAR, P_M, 0.0)
    m_wrong_06 = K_M * (1.0 - 0.6 * 0.6) * (M_STAR ** (2.0 / 3.0)) * (P_M ** (1.0 / 3.0)) / 203.25
    r_wrong = m_wrong_06 / m_approx(K_M, M_STAR, P_M, 0.0)
    m_wrong_934 = K_M * (1.0 - E_M * E_M) * (M_STAR ** (2.0 / 3.0)) * (P_M ** (1.0 / 3.0)) / 203.25
    print(f"e=0.6 ratio sqrt(1-e^2)={r_ok:.4f} (4/5=0.8000); wrong (1-e^2)={r_wrong:.4f} (16/25=0.6400)")
    print(f"Wrong (1-e^2) mass at e=0.934: {m_wrong_934:.4f} M_J")


if __name__ == "__main__":
    main()
