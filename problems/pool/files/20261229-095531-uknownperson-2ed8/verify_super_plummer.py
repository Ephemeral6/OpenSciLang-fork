"""Independent verification of pool/legacy-8aa4436c4dc5 (pysr-fitted, arXiv:2611.35205v1).

Uses only Python stdlib (math). Does not read or execute author-supplied code.
Inputs are transcribed directly from arXiv:2611.35205v1 (SHA-256
a05542d90a322636b6d126e92b3a7619a9525524fa7fa4406623dc45994b5e2c).
"""
import math

Q_HALO02 = 11.95
R_S = 27.1      # kpc (Table 3 NFW fit for Halo 02)
R_200M = 427.0  # kpc (Fig. 1 Halo 02)
C_FIXED = 0.391
NU_MED = 5.132
NU_ERR = 0.019
FORM1_C = 1.910e-3
FORM1_NU = 2.347


def beta_fn(a, b):
    return math.gamma(a) * math.gamma(b) / math.gamma(a + b)


def integrate_polytrope(nu, C, xi0=1e-4, dt=1e-3, xi_max=1e7, stop_at_zero=False):
    """Integrate Psi'' + (2/x)Psi' = -Psi^n in t=ln(x) using (Psi, u=dPsi/dt) via RK4.

    This uses a different state variable (u = x * dPsi/dx) than mass-variable m(x).
    Enclosed dimensionless mass satisfies m(x) = -x^2 Psi'(x) = -x * u(x), and M_hat = m / k.
    """
    n = nu + 1.5
    B = beta_fn(nu + 1.0, 1.5)
    k = math.sqrt(16.0 * math.sqrt(2.0) * (math.pi ** 2) * C * math.sqrt(Q_HALO02) * B)
    rho0 = 4.0 * math.sqrt(2.0) * math.pi * C * (Q_HALO02 ** 1.5) * B
    sig0 = 1.0 / math.sqrt(nu + 2.5)

    # Regular central Taylor expansion at x = xi0
    th = 1.0 - (xi0 ** 2) / 6.0 + n * (xi0 ** 4) / 120.0
    u = -(xi0 ** 2) / 3.0 + n * (xi0 ** 4) / 30.0
    t = math.log(xi0)
    t_end = math.log(xi_max)
    xi_vir = k * (R_200M / R_S)
    t_vir = math.log(xi_vir)

    def rhs(tt, y, uu):
        x2 = math.exp(2.0 * tt)
        return uu, -uu - x2 * (y ** n if y > 0.0 else 0.0)

    g_vir = m_vir = None
    while t < t_end - 1e-15:
        h = min(dt, t_end - t)
        k1y, k1u = rhs(t, th, u)
        k2y, k2u = rhs(t + 0.5 * h, th + 0.5 * h * k1y, u + 0.5 * h * k1u)
        k3y, k3u = rhs(t + 0.5 * h, th + 0.5 * h * k2y, u + 0.5 * h * k2u)
        k4y, k4u = rhs(t + h, th + h * k3y, u + h * k3u)
        nt = t + h
        nth = th + (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
        nu_val = u + (h / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
        if stop_at_zero and nth <= 0.0:
            f = th / (th - nth)
            xi_z = math.exp(t + f * h)
            return {"n": n, "k": k, "xi_trunc": xi_z, "r_trunc_kpc": xi_z / k * R_S}
        if g_vir is None and nt >= t_vir:
            f = (t_vir - t) / h
            th_v = th + f * (nth - th)
            u_v = u + f * (nu_val - u)
            g_vir = -n * u_v / th_v
            m_vir = (-xi_vir * u_v) / k
        t, th, u = nt, nth, nu_val

    xi_f = math.exp(t)
    lam = 2.0 / (n - 1.0)
    return {
        "n": n,
        "k": k,
        "rho0": rho0,
        "sig0": sig0,
        "damping": (n - 5.0) / (n - 1.0),
        "lam": lam,
        "gamma_out": 2.0 * n / (n - 1.0),
        "mass_exp": 3.0 - 2.0 * n / (n - 1.0),
        "g_vir": g_vir,
        "m_vir": m_vir,
        "g_end": -n * u / th,
        "m_end": (-xi_f * u) / k,
        "r_end_mpc": (xi_f / k) * R_S / 1000.0,
    }


def main():
    print("1. Super-Plummer polytrope analysis & RK4 convergence (state=[Psi, dPsi/dt])")
    med = integrate_polytrope(NU_MED, C_FIXED, xi0=1e-4, dt=1e-3)
    fine = integrate_polytrope(NU_MED, C_FIXED, xi0=1e-5, dt=5e-4)
    print(f"  n = {med['n']:.3f} ({(NU_MED - 3.5)/NU_ERR:.1f} spreads of 0.019 above nu=3.5 / n=5)")
    print(f"  Eq.(B4) damping (n-5)/(n-1) = {med['damping']:+.5f}")
    print(f"  lambda = {med['lam']:.5f}, gamma_out = {med['gamma_out']:.5f}, M(<r) ~ r^{med['mass_exp']:.5f}")
    print(f"  hat_rho(0) = {med['rho0']:.4f}, hat_sigma_r(0) = {med['sig0']:.6f}")
    print(f"  Halo 02: gamma(R200m) = {med['g_vir']:.4f}, Mhat_vir = {med['m_vir']:.4f}")
    print(f"  At xi=1e7 (r={med['r_end_mpc']:.1f} Mpc): gamma = {med['g_end']:.5f}, Mhat = {med['m_end']:.2f} ({med['m_end']/med['m_vir']:.1f}x M_vir)")
    print(f"  Grid conv diffs: dg_vir={abs(med['g_vir']-fine['g_vir']):.2e}, dm_vir={abs(med['m_vir']-fine['m_vir']):.2e}, rel_dm_end={abs(med['m_end']-fine['m_end'])/fine['m_end']:.2e}")
    print(f"  Vs reference Mhat_vir=1.8890 (pysr-ratio, not re-integrated here): ratio={med['m_vir']/1.8890:.4f}, deficit={(1-med['m_vir']/1.8890)*100:.1f}%")

    for tag, nu in [("-0.019", NU_MED - NU_ERR), ("+0.019", NU_MED + NU_ERR)]:
        r = integrate_polytrope(nu, C_FIXED)
        print(f"  {tag} (nu={nu:.3f}, n={r['n']:.3f}): gamma_out={r['gamma_out']:.5f}, gamma(R200m)={r['g_vir']:.4f}, Mhat_vir={r['m_vir']:.4f}, Mhat(1e7)={r['m_end']:.1f}")

    print("\n2. Form 1 proxy regression on 400-point grid [0.031, 0.996]")
    grid = [0.031 + i * (0.996 - 0.031) / 399.0 for i in range(400)]
    x = [math.log10(e) for e in grid]
    y = [math.log10(FORM1_C) + FORM1_NU * math.log10(e / (1.0 - e)) for e in grid]
    c_fix = math.log10(C_FIXED)
    nu_fix = sum((yi - c_fix) * xi for xi, yi in zip(x, y)) / sum(xi * xi for xi in x)
    msle_fix = sum((c_fix + nu_fix * xi - yi) ** 2 for xi, yi in zip(x, y)) / len(grid)
    mx = sum(x) / len(x)
    my = sum(y) / len(y)
    nu_ols = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y)) / sum((xi - mx) ** 2 for xi in x)
    c_ols = my - nu_ols * mx
    msle_free = sum((c_ols + nu_ols * xi - yi) ** 2 for xi, yi in zip(x, y)) / len(grid)
    res_free = integrate_polytrope(nu_ols, 10.0 ** c_ols)
    print(f"  Fixed C=0.391: nu_opt={nu_fix:.4f} (diff vs 5.132: {nu_fix-NU_MED:+.4f}), proxy MSLE={msle_fix:.4f}")
    print(f"  Free C & nu  : C_free={10**c_ols:.5f}, nu_free={nu_ols:.4f}, n={res_free['n']:.4f}, gamma_out={res_free['gamma_out']:.4f}, M~r^{res_free['mass_exp']:.4f}, proxy MSLE={msle_free:.4f} ({msle_free/0.170:.2f}x > 0.170)")
    print(f"  Free-C Halo02: gamma(R200m)={res_free['g_vir']:.4f}, Mhat_vir={res_free['m_vir']:.4f}, Mhat(1e7)={res_free['m_end']:.1f}")
    print(f"  Endpoint eps=0.996: Form1={FORM1_C*(0.996/0.004)**FORM1_NU:.2f}, fixed-C power law={C_FIXED*(0.996**nu_fix):.4f}")

    print("\n3. Comparison with pysr-power (nu=ln 10, C=0.391) & Table 2 score")
    pwr = integrate_polytrope(math.log(10.0), C_FIXED, stop_at_zero=True)
    print(f"  pysr-power: n={pwr['n']:.3f}, r_trunc={pwr['r_trunc_kpc']:.2f} kpc ({pwr['r_trunc_kpc']/R_200M:.3f} R_vir)")
    print(f"  Score=0.849 (dC=2): exp(2*0.849) = {math.exp(2*0.849):.3f}x; Av. Halo MSLE 2.658/0.483 = {2.658/0.483:.3f}x; 0.483/0.170 = {0.483/0.170:.2f}x")


if __name__ == "__main__":
    main()
