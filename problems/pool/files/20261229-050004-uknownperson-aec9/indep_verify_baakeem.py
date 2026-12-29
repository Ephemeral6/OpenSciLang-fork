"""Independent verification of legacy-8f6e425f3615 (Baakeem et al. 2021 Table 8 Boussinesq applicability).

Portable stdlib-only script. Does NOT import or execute any author script.
Runs identically under normal Python 3 and python -O (uses explicit check(), no assert).
"""

from fractions import Fraction as F
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def convert_cavity(H, dT, Tw, nu, alpha, beta, g, tau_f, N):
    if not (H > 0 and 0 < dT < Tw):
        raise ValueError("Require H > 0 and 0 < dT < Tw (K)")
    t_o = H * H / alpha              # alpha* = 1
    nu_ls = (tau_f - 0.5) / 3.0      # D2Q9 BGK: c_s^2 = 1/3
    alpha_ls = nu_ls * (alpha / nu)  # Pr invariance
    tau_e = 3.0 * alpha_ls + 0.5
    t_ls = (N * N) / alpha_ls
    Ra = g * beta * dT * (H ** 3) / (nu * alpha)
    Pr = nu / alpha
    u_phys = math.sqrt(g * beta * dT * H)
    u_star = u_phys * t_o / H
    u_ls = u_star * N / t_ls
    beta_star = beta * Tw
    g_star = g * (t_o ** 2) / H
    g_ls = g_star * N / (t_ls ** 2)
    return dict(
        Ra=Ra, Pr=Pr, t_o=t_o, nu_ls=nu_ls, alpha_ls=alpha_ls, tau_e=tau_e,
        t_ls=t_ls, u=u_phys, u_star=u_star, u_ls=u_ls,
        beta_star=beta_star, g_star=g_star, g_ls=g_ls,
    )


def main():
    H, Tw, Te = 0.02, 1549.27, 298.15
    dT = Tw - Te
    rho, nu, alpha, beta, g, tau_f, N = 1.2, 1.56e-5, 2.14e-5, 3.4e-3, 9.81, 0.7, 400
    res = convert_cavity(H, dT, Tw, nu, alpha, beta, g, tau_f, N)

    print("=== 1. Table 8 conversion chain ===")
    printed = {
        "t_o": 18.6916, "beta_star": 5.2675, "g_star": 1.7137e5,
        "u": 0.9136, "u_star": 853.7985, "tau_e": 0.7744,
        "t_ls": 1.7495e6, "g_ls": 2.2395e-5, "u_ls": 0.1952,
        "nu_ls": 6.6667e-2, "alpha_ls": 9.1453e-2, "Pr": 7.2897e-1,
    }
    max_rel = 0.0
    for k, pv in printed.items():
        rel = abs(res[k] / pv - 1.0)
        max_rel = max(max_rel, rel)
        print(f"  {k:10s}: calc={res[k]:.6g}  printed={pv:.6g}  rel={rel:.3e}")
        check(rel < 5e-4, f"{k} rel={rel}")
    print(f"  m_o_phys={rho*H**3:.6g} (printed 9.6e-6), m_o_ls={N**3:.6g} (printed 6.4e7), T_room*={Te/Tw:.6f} (printed 0.1924)")
    print(f"  Ra={res['Ra']:.2f} (rel to 1e6={abs(res['Ra']/1e6-1):.3e}), sqrt(Ra*Pr)={math.sqrt(res['Ra']*res['Pr']):.4f}")
    print(f"  max rel diff (12 core entries)={max_rel:.3e}")

    print("\n=== 2. Linear Boussinesq density factor (Eq. 96) ===")
    Tref = 0.5 * (Tw + Te)
    f_hot, f_cold = 1.0 - beta * (Tw - Tref), 1.0 - beta * (Te - Tref)
    print(f"  Table 8: dT={dT:.2f} K, T_ref={Tref:.2f} K, beta*dT={beta*dT:.4f}, factor=[{f_hot:.4f}, {f_cold:.4f}]")
    check(f_hot < 0 < f_cold, "negative hot-wall density factor")
    Tref_ex = 0.5 * (500.0 + 298.0)
    print(f"  Sec 2.2: dT=202.0 K, T_ref={Tref_ex:.1f} K, beta*dT={beta*202:.4f}, "
          f"factor=[{1-beta*(500-Tref_ex):.4f}, {1-beta*(298-Tref_ex):.4f}]")
    check(1 - beta * (500 - Tref_ex) > 0, "Sec 2.2 stays positive")

    print("\n=== 3. Equivalent dT=10 K rescaling ===")
    dT2, Tw2 = 10.0, Te + 10.0
    H2 = (res["Ra"] * nu * alpha / (g * beta * dT2)) ** (1.0 / 3.0)
    r2 = convert_cavity(H2, dT2, Tw2, nu, alpha, beta, g, tau_f, N)
    print(f"  dT=10 K, Tw={Tw2:.2f} K -> H2={H2:.5f} m, beta*dT={beta*dT2:.4f}, factor=1 +/- {0.5*beta*dT2:.4f}")
    for k in ("Ra", "Pr", "tau_e", "u_ls"):
        check(abs(r2[k] / res[k] - 1.0) < 1e-12, f"invariant {k}")
    p1 = res["g_ls"] * res["beta_star"] * (dT / Tw)
    p2 = r2["g_ls"] * r2["beta_star"] * (dT2 / Tw2)
    tgt = res["u_ls"] ** 2 / N
    check(abs(p1 / tgt - 1.0) < 1e-12 and abs(p2 / tgt - 1.0) < 1e-12, "product invariance")
    print(f"  g_ls*beta_ls*dTheta_ls = {p1:.8e} == u_ls^2/N = {tgt:.8e}")
    print(f"  g_ls ratio={r2['g_ls']/res['g_ls']:.4f}, beta_ls={r2['beta_star']:.4f}, T_east*={Te/Tw2:.4f}")

    for bad in ((0.0, 10.0, 300.0), (0.02, 300.0, 300.0), (0.02, -5.0, 300.0)):
        try:
            convert_cavity(bad[0], bad[1], bad[2], nu, alpha, beta, g, tau_f, N)
        except ValueError:
            continue
        raise RuntimeError(f"Expected ValueError for {bad}")
    print("  OK domain negative controls")

    print("\n=== 4. Exact rational D2Q9 BGK + Luo forcing moment check ===")
    e = [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (-1, -1), (1, -1)]
    w = [F(4, 9)] + [F(1, 9)] * 4 + [F(1, 36)] * 4
    f = [F(n, 100) for n in (42, 12, 10, 9, 11, 4, 3, 5, 4)]
    tau, Fx, Fy = F(7, 10), F(3, 10**6), F(7, 10**5)
    rho_f = sum(f)
    ux = sum(fi * ex for fi, (ex, _) in zip(f, e)) / rho_f
    uy = sum(fi * ey for fi, (_, ey) in zip(f, e)) / rho_f

    def feq(i):
        ex, ey = e[i]
        eu = 3 * (ex * ux + ey * uy)
        return w[i] * rho_f * (1 + eu + eu * eu / 2 - F(3, 2) * (ux * ux + uy * uy))

    post = [f[i] + (feq(i) - f[i]) / tau + 3 * w[i] * (e[i][0] * Fx + e[i][1] * Fy) for i in range(9)]
    check(sum(post) == rho_f, "mass")
    check(sum(p * ex for p, (ex, _) in zip(post, e)) == rho_f * ux + Fx, "mx")
    check(sum(p * ey for p, (_, ey) in zip(post, e)) == rho_f * uy + Fy, "my")
    post_bad = [f[i] + (feq(i) - f[i]) / tau + w[i] * (e[i][0] * Fx + e[i][1] * Fy) for i in range(9)]
    check(sum(p * ey for p, (_, ey) in zip(post_bad, e)) - rho_f * uy == Fy / 3, "negative control")
    print(f"  OK mass={rho_f}, d(rho*ux)={Fx}, d(rho*uy)={Fy}; missing 1/c_s^2 control gives Fy/3")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
