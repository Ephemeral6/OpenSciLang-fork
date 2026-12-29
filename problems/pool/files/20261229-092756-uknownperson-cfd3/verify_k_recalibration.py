"""Independent verification of isotropic Eq. (3) K-field modulus recalibration.

Reference: Haddadi & Tabarraei, C 2025, 11(3), 40, doi:10.3390/c11030040.
Target record: legacy-6136c6293146.
Uses Python standard library only (fractions, math).
"""

from fractions import Fraction
import math


def kolosov_plane_stress(nu):
    return (3 - nu) / (1 + nu)


def eq3_disp(k1, k2, e_mod, nu, r, theta):
    """Isotropic plane-stress asymptotic displacement field, Eq. (3)."""
    kappa = kolosov_plane_stress(nu)
    pref = (1 + nu) / e_mod * math.sqrt(r / (2 * math.pi))
    s, c = math.sin(theta / 2), math.cos(theta / 2)
    ux = pref * (k1 * c * (kappa - 1 + 2 * s * s) + k2 * s * (kappa + 1 + 2 * c * c))
    uy = pref * (k1 * s * (kappa + 1 - 2 * c * c) - k2 * c * (kappa - 1 - 2 * s * s))
    return ux, uy


def fit_k_ls(points, e_mod, nu):
    """Ordinary least-squares fit of (K_I, K_II) from (r, theta, ux, uy) given (E, nu)."""
    a11 = a12 = a22 = b1 = b2 = 0.0
    for r, theta, ux, uy in points:
        g1x, g1y = eq3_disp(1.0, 0.0, e_mod, nu, r, theta)
        g2x, g2y = eq3_disp(0.0, 1.0, e_mod, nu, r, theta)
        a11 += g1x * g1x + g1y * g1y
        a12 += g1x * g2x + g1y * g2y
        a22 += g2x * g2x + g2y * g2y
        b1 += g1x * ux + g1y * uy
        b2 += g2x * ux + g2y * uy
    det = a11 * a22 - a12 * a12
    k1 = (a22 * b1 - a12 * b2) / det
    k2 = (a11 * b2 - a12 * b1) / det
    ss_res = 0.0
    ss_ref = 0.0
    for r, theta, ux, uy in points:
        px1, py1 = eq3_disp(k1, k2, e_mod, nu, r, theta)
        ss_res += (ux - px1) ** 2 + (uy - py1) ** 2
        ss_ref += ux * ux + uy * uy
    rel_rms = math.sqrt(ss_res / ss_ref) if ss_ref > 0 else 0.0
    return k1, k2, rel_rms


def main():
    print("=== 1. Exact rational check: (1+nu)*(kappa+1) at theta=pi ===")
    nus = [
        Fraction(35, 1000),
        Fraction(61, 1000),
        Fraction(72, 1000),
        Fraction(-22, 1000),
        Fraction(-25, 1000),
        Fraction(0),
        Fraction(3, 10),
    ]
    for nu in nus:
        kappa = (3 - nu) / (1 + nu)
        # At theta=pi: sin(pi/2)=1, cos(pi/2)=0
        coef_uy_m1 = (1 + nu) * 1 * (kappa + 1 - 2 * 0)
        coef_ux_m2 = (1 + nu) * 1 * (kappa + 1 + 2 * 0)
        assert coef_uy_m1 == 4 and coef_ux_m2 == 4
        print(f"nu={str(nu):>7s}  kappa={str(kappa):>11s}  uy_I={coef_uy_m1}  ux_II={coef_ux_m2}")

    print("\n=== 2. Boundary LSQ recalibration (R=65 A, 36 angles, fixed nu=0.035) ===")
    r_bound = 65e-10
    thetas = [2 * math.pi * i / 36 - math.pi for i in range(36)]
    pts_even = [(r_bound, th, *eq3_disp(9e6, 0.0, 657e9, 0.035, r_bound, th)) for th in thetas]
    for e_alt in (657e9, 860e9, 919e9):
        k1, k2, rel_rms = fit_k_ls(pts_even, e_alt, 0.035)
        expected = 9.0 * (e_alt / 657e9)
        print(
            f"used E=657, fit E={e_alt/1e9:5.0f}: K_I={k1/1e6:8.4f} MPa*sqrt(m) "
            f"(exact={expected:8.4f}), K_II={k2/1e6:.2e}, rel_rms={rel_rms:.2e}"
        )

    print("\n=== 3. Positive control: full-field invariance across r, theta, phi ===")
    max_rel = 0.0
    for r in (1e-10, 30e-10, 65e-10):
        for th in [i * math.pi / 12 for i in range(-12, 13)]:
            for phi_deg in (0, 30, 60, 90):
                a = math.radians(phi_deg)
                u1 = eq3_disp(9e6 * math.cos(a), 9e6 * math.sin(a), 657e9, 0.035, r, th)
                k2_scaled = 9e6 * 860.0 / 657.0
                u2 = eq3_disp(k2_scaled * math.cos(a), k2_scaled * math.sin(a), 860e9, 0.035, r, th)
                for x, y in zip(u1, u2):
                    if abs(x) > 1e-30:
                        max_rel = max(max_rel, abs(y / x - 1.0))
    print(f"max rel diff (K=9,E=657) vs (K=9*860/657,E=860), nu=0.035: {max_rel:.3e}")

    print("\n=== 4. Negative control: varying nu at fixed E=657 GPa ===")
    for nu_alt in (0.035, 0.061, 0.072, 0.30):
        k1, k2, rel_rms = fit_k_ls(pts_even, 657e9, nu_alt)
        print(f"fit nu={nu_alt:.3f} (true 0.035): K_I={k1/1e6:.4f} MPa*sqrt(m), rel_rms={rel_rms:.3e}")

    print("\n=== 5. Exact rational K-ratio sensitivity & positive control ===")
    k_even = Fraction(9)
    k_odd = Fraction(119, 10)
    e_ex, e_ey, e_odd = Fraction(657), Fraction(919), Fraction(860)
    print(f"Reported K_odd/K_even = {k_odd/k_even} = {float(k_odd/k_even):.6f}")

    # Positive control: uniform rescaling of both moduli by c
    c = Fraction(860, 657)
    assert (k_odd * c) / (k_even * c) == k_odd / k_even
    print(f"Positive control (both scaled by 860/657): K_odd/K_even = {float((k_odd*c)/(k_even*c)):.6f} (unchanged)")

    for label, used, alt in [
        ("2-even 657->919", e_ex, e_ey),
        ("2-even 919->657", e_ey, e_ex),
        ("2-even 657->860", e_ex, e_odd),
        ("2-even 919->860", e_ey, e_odd),
    ]:
        k_re = k_even * alt / used
        ratio = k_odd / k_re
        print(f"{label:16s}: K_even={float(k_re):8.4f} MPa*sqrt(m), K_odd/K_even={float(ratio):.4f}")

    print("\n=== 6. Implied boundary displacement ratio & conditional G=K^2/E ratio ===")
    for name, ee in [("E_x=657", e_ex), ("E_y=919", e_ey), ("E_odd=860", e_odd)]:
        disp_ratio = (k_odd / e_odd) / (k_even / ee)
        g_ratio = (k_odd * k_odd / e_odd) / (k_even * k_even / ee)
        print(f"{name:10s}: E_odd/E_even={float(e_odd/ee):.4f}, uy_odd/uy_even={float(disp_ratio):.4f}, G_odd/G_even={float(g_ratio):.4f}")

    print("\n=== 7. Displacement magnitudes & radial derivative vs radial strain at theta=pi ===")
    for name, kv, ev in [
        ("2-even K=9 E=657", 9e6, 657e9),
        ("2-even K=9 E=860", 9e6, 860e9),
        ("2-odd K=11.9 E=860", 11.9e6, 860e9),
    ]:
        ux, uy = eq3_disp(kv, 0.0, ev, 0.035, r_bound, math.pi)
        print(f"{name:20s}: ux={ux*1e10:.3e} A, uy={uy*1e10:.4f} A")
    ux_e, uy_e = eq3_disp(9e6, 0.0, 657e9, 0.035, r_bound, math.pi)
    print(f"u_y/R = {uy_e/r_bound:.4f}, du_y/dr = u_y/(2R) = {uy_e/(2*r_bound):.4f}, du_r/dr (= -du_x/dr) = {-ux_e/(2*r_bound):.3e}")

    print("\n=== 8. Radius scaling & Fig 13a text drops ===")
    print(f"sqrt(100/65) = {math.sqrt(100/65):.4f}")
    m1_drop = 1 - Fraction(52, 10) / Fraction(10)
    m2_drop = 1 - Fraction(95, 10) / Fraction(115, 10)
    print(f"Fig 13a 0->2000 K mode I drop  = {m1_drop} = {float(m1_drop):.4f}")
    print(f"Fig 13a 0->2000 K mode II drop = {m2_drop} = {float(m2_drop):.4f}")


if __name__ == "__main__":
    main()
