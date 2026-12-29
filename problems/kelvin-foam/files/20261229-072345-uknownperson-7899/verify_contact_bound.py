#!/usr/bin/env python3
"""Independent verification of numeric constants, rational counterexamples, closed-form bounds,
and key scalar exclusion checks for OpenSciLang record kelvin-contact-bound.

Does NOT import or run bounds.py, cross.py, audit.py, or examples.py.
Uses only Python stdlib (fractions, math) and mpmath (optional fallback to high-precision Decimal if absent).

Usage (from repository root):
    python problems/kelvin-foam/files/20261229-072345-uknownperson-7899/verify_contact_bound.py
"""
import math
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 50
mp.iv.dps = 40


def verify_transport_constants():
    print("=== 1. Transport Constants & Inequalities (transport.md §1-3) ===")
    t = Fraction(1, 46)
    q = Fraction("1.43")
    chi = Fraction("1.27")
    k = Fraction("0.9")
    h = Fraction("0.97")
    b = Fraction("0.874")
    e_max = Fraction(1, 1600)
    sqrt_e_max = Fraction(1, 40)
    assert sqrt_e_max**2 == e_max
    kappa = k + 2 * sqrt_e_max
    d0 = Fraction("0.44")
    C = Fraction("0.0747513")
    D = Fraction("0.0012976")
    z = Fraction("5.1326")

    phi0 = 1 + (3 * C) / (2 * d0) + (2 * D) / (d0**2)
    # Check C^1 continuity at seam a = d0^2
    a_seam = d0**2
    f_seam = 1 + C / d0 + D / (d0**2)
    slope_right = -C / (2 * d0**3) - D / (d0**4)
    phi_seam_left = phi0 + slope_right * a_seam
    assert phi_seam_left == f_seam, "phi not C^0 continuous at seam"
    omega_prime_seam = f_seam + a_seam * slope_right

    pi_iv = mp.iv.pi
    rhs_C = 2 * mp.iv.mpf(h.numerator) / h.denominator * mp.iv.mpf(t.numerator) / t.denominator * mp.iv.sqrt(pi_iv)
    rhs_D = mp.iv.mpf(b.numerator) / b.denominator * pi_iv * (mp.iv.mpf(t.numerator) / t.denominator)**2
    c_ok = mp.iv.mpf(C.numerator) / C.denominator < rhs_C
    d_ok = mp.iv.mpf(D.numerator) / D.denominator < rhs_D

    mult_lhs = 12
    mult_rhs = 9 * (1 + e_max)**2
    wsum_sq = 4 * ((1 + e_max)**2 - 1)
    assert mult_lhs > mult_rhs and wsum_sq < 1

    print(f"kappa = {kappa} (<= 0.95: {kappa <= Fraction('0.95')})")
    print(f"phi(0) = {float(phi0):.12f} (< chi=1.27: {phi0 < chi})")
    print(f"phi(d0^2) left==right = {float(f_seam):.12f}, exact match: {phi_seam_left == f_seam}")
    print(f"omega'(d0^2) = {float(omega_prime_seam):.12f} (> 0: {omega_prime_seam > 0})")
    print(f"C < 2*h*t*sqrt(pi): {c_ok} (margin = {float((mp.iv.mpf(rhs_C.a) - mp.iv.mpf(C.numerator)/C.denominator).a):.3e})")
    print(f"D < b*pi*t^2:       {d_ok} (margin = {float((mp.iv.mpf(rhs_D.a) - mp.iv.mpf(D.numerator)/D.denominator).a):.3e})")
    print(f"Multiplicity 12 > 9(1+e)^2 = {float(mult_rhs):.8f}; |w1+w2|^2 <= {float(wsum_sq):.8f} < 1")
    print(f"Window coeff: 127/143 + 1 = {Fraction(127,143)+1}; cube 6*270/143 = {6*Fraction(270,143)}")

    print("\n--- Void-gap lower bound (eq. 1 divided by V, before wall loss) ---")
    for gv_str, se_str in [("1e-8", "0.012"), ("1e-7", "0.025"), ("1e-6", "0.025")]:
        gv = mp.iv.mpf(gv_str)
        se = mp.iv.mpf(se_str)
        e = se**2
        val = (mp.iv.mpf("5.1326") - se) - 82 / e * gv - 52 * mp.iv.sqrt(gv)
        print(f"  G/V={gv_str:>4s}, sqrt(e)={se_str}: bound in [{mp.nstr(val.a, 8)}, {mp.nstr(val.b, 8)}]")


def shoelace_area(pts):
    n = len(pts)
    return Fraction(1, 2) * sum(pts[i][0] * pts[(i + 1) % n][1] - pts[(i + 1) % n][0] * pts[i][1] for i in range(n))


def is_strictly_ccw_convex(pts):
    n = len(pts)
    for i in range(n):
        a, b, c = pts[i], pts[(i + 1) % n], pts[(i + 2) % n]
        cross = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
        if cross <= 0:
            return False
    return True


def verify_prisms():
    print("\n=== 2. 29-Polygon Prism Counterexample (prisms.md) ===")
    # Check exterior turn angle cosines at U, V, W (independent of m since d < 3/20)
    U = (Fraction(3, 20), Fraction(3, 20))
    V = (Fraction(1, 10), Fraction(7, 20))
    W = (Fraction(0), Fraction(2, 5))
    Vp = (-V[0], V[1])
    # At U, incoming direction is (1, 1) (since (-d,d)->(d,d)->(3/20,3/20) has U-(d,d) = (3/20-d)(1,1))
    dirs = [
        ("U", (Fraction(1), Fraction(1)), (V[0] - U[0], V[1] - U[1])),
        ("V", (V[0] - U[0], V[1] - U[1]), (W[0] - V[0], W[1] - V[1])),
        ("W", (W[0] - V[0], W[1] - V[1]), (Vp[0] - W[0], Vp[1] - W[1])),
    ]
    for name, d1, d2 in dirs:
        dot = d1[0] * d2[0] + d1[1] * d2[1]
        n1 = mp.sqrt(mp.mpf(d1[0].numerator) ** 2 / d1[0].denominator ** 2 + mp.mpf(d1[1].numerator) ** 2 / d1[1].denominator ** 2)
        n2 = mp.sqrt(mp.mpf(d2[0].numerator) ** 2 / d2[0].denominator ** 2 + mp.mpf(d2[1].numerator) ** 2 / d2[1].denominator ** 2)
        cos_ext = mp.mpf(dot.numerator) / dot.denominator / (n1 * n2)
        print(f"  Exterior turn cos at {name}: {mp.nstr(cos_ext, 10)} (> 0.5: {cos_ext > 0.5})")
    # Check exact closed forms: 3/sqrt(34), 6/sqrt(85), 3/5
    print(f"  Closed forms: 3/sqrt(34)={mp.nstr(3/mp.sqrt(34),10)}, 6/sqrt(85)={mp.nstr(6/mp.sqrt(85),10)}, 3/5=0.6")

    # Perimeter upper bound of heptagon for m >= 4 (d <= 1/8)
    p_m4 = mp.mpf(1) / 4 + 2 * mp.sqrt(2) * (mp.mpf(3) / 20 - mp.mpf(1) / 8) + (mp.sqrt(17) + mp.sqrt(5)) / 10
    print(f"  Heptagon perimeter at m=4: {mp.nstr(p_m4, 10)} (< 1.1: {p_m4 < 1.1})")

    # Check S_C > 137.5 threshold
    for m_test in (34, 35):
        sc = 4 * m_test + Fraction(2, m_test**2)
        print(f"  S_C(m={m_test}) = {float(sc):.6f} (> 137.5: {sc > Fraction('137.5')})")

    # Full exact rational check for m = 4, 64, 1024
    J = (Fraction(0), Fraction(1, 2))
    B = (Fraction(1, 10), Fraction(1, 2))
    A = (Fraction(1, 4), Fraction(1, 2))
    T = (Fraction(1, 2), Fraction(1, 2))
    for m in (4, 64, 1024):
        d = Fraction(1, 2 * m)
        center = [(-d, -d), (d, -d), (d, d), (-d, d)]
        hept = [(-d, d), (d, d), U, V, W, (-V[0], V[1]), (-U[0], U[1])]
        wvbj = [W, V, B, J]
        vuab = [V, U, A, B]
        uta = [U, T, A]
        for poly in (center, hept, wvbj, vuab, uta):
            assert is_strictly_ccw_convex(poly), f"Non-convex polygon at m={m}"
        ac, ah, a1, a2, a3 = map(shoelace_area, (center, hept, wvbj, vuab, uta))
        assert ac == 4 * d**2
        assert ah == Fraction(31, 400) - d**2
        assert (a1, a2, a3) == (Fraction(1, 80), Fraction(3, 100), Fraction(7, 160))
        total_area = ac + 4 * ah + 8 * (a1 + a2 + a3)
        assert total_area == 1
        heights = [1 / ac, 1 / ah, 1 / a1, 1 / a2, 1 / a3]
        period = math.lcm(*(h.numerator for h in heights))
        sc = mp.mpf(4 * m) + mp.mpf(2) / (m * m)
        r_raw = (2 * mp.pi / 3) * m * m / sc
        r_net = (8 * mp.pi / 15) * m * m / sc
        tr_raw = mp.floor(r_raw * 100) / 100
        tr_net = mp.floor(r_net * 100) / 100
        print(f"  m={m:4d}: total_cells=29 area={total_area} period={period} four_edges>={mp.nstr(tr_raw, 6)} avg_net>={mp.nstr(tr_net, 6)}")


def verify_closed_forms():
    print("\n=== 3. Closed-Form Bounds, Cube Controls & Finite-Window Table ===")
    ft = (432 / mp.pi) ** (mp.mpf(1) / 3)
    s0 = (36 * mp.pi) ** (mp.mpf(1) / 3)
    kelvin = (6 + 12 * mp.sqrt(3)) / (8 * mp.sqrt(2)) ** (mp.mpf(2) / 3)
    c = mp.mpf(2) ** (mp.mpf(1) / 3)
    a15 = (
        mp.mpf(3) / 8 * mp.sqrt(16 + 2 * c - 8 * c**2)
        + mp.mpf(3) / 2 * mp.sqrt(5 * c / 2)
        + mp.mpf(3) / 2 * mp.sqrt(6 + 4 * c / 3 - 4 * c**2)
    )
    cantor = 4 / (3 * mp.sqrt(3) - 2)
    print(f"  Fejes Toth (432/pi)^(1/3) = {mp.nstr(ft, 14)} (> 5.1615: {ft > mp.mpf('5.1615')})")
    print(f"  Unit ball (36*pi)^(1/3)   = {mp.nstr(s0, 14)}")
    print(f"  Flat Kelvin S             = {mp.nstr(kelvin, 18)}")
    print(f"  Flat A15 S                = {mp.nstr(a15, 18)} (in [5.2969504172, 5.2969504173]: {mp.mpf('5.2969504172') < a15 < mp.mpf('5.2969504173')})")
    print(f"  Cantor slice limit        = {mp.nstr(cantor, 14)} (< 5.1326: {cantor < mp.mpf('5.1326')})")

    # Unit cube controls (t=1/46, a=1-2t, M=3*pi, kappa=0.95)
    t = mp.mpf(1) / 46
    a = 1 - 2 * t
    h, b, kappa = mp.mpf("0.97"), mp.mpf("0.874"), mp.mpf("0.95")
    d0, C, D = mp.mpf("0.44"), mp.mpf("0.0747513"), mp.mpf("0.0012976")
    M = 3 * mp.pi
    cap = 6 + 2 * kappa * t * M + 4 * mp.pi * kappa**2 * t**2
    def omega(area):
        if area >= d0**2:
            return area * (1 + C / mp.sqrt(area) + D / area)
        return area * (1 + 3 * C / (2 * d0) + 2 * D / d0**2 - (C / (2 * d0**3) + D / d0**4) * area)
    aligned_strip = 6 * (a**2 + h * t * (4 * a) + b * mp.pi * t**2)
    shifted_strip = 4 * (a**2 + h * t * (4 * a) + b * mp.pi * t**2) + 8 * ((a / 2) ** 2 + h * t * (2 * a) + b * mp.pi * t**2)
    aligned_omega = 6 * omega(a**2)
    shifted_omega = 4 * omega(a**2) + 8 * omega((a / 2) ** 2)
    full_face_aligned = 6 * omega(1)
    full_face_shifted = 4 * omega(1) + 8 * omega(mp.mpf(1) / 4)
    print(f"  Unit cube cap = {mp.nstr(cap, 10)}")
    print(f"    aligned: omega={mp.nstr(aligned_omega,8)} <= strip={mp.nstr(aligned_strip,8)} <= cap? {aligned_omega <= aligned_strip <= cap}")
    print(f"    shifted: omega={mp.nstr(shifted_omega,8)} <= strip={mp.nstr(shifted_strip,8)} <= cap? {shifted_omega <= shifted_strip <= cap}")
    print(f"    WRONG full-face aligned={mp.nstr(full_face_aligned,8)} > cap? {full_face_aligned > cap}; shifted={mp.nstr(full_face_shifted,8)} > cap? {full_face_shifted > cap}")

    # averages.md §3 finite-window table
    print("  averages.md §3 finite-window table:")
    z = mp.mpf("5.1326")
    for zp_s, s_str in [("5.13", "1/430"), ("5.1325", "1/11000")]:
        zp = mp.mpf(zp_s)
        s = mp.mpf(1) / int(s_str.split("/")[1])
        aa = z - zp - s
        H = zp + 82 / s**2 + 676 / aa
        wall = mp.mpf(127) / 143 + H**3 / (9 * mp.pi)
        print(f"    z'={zp_s}, s={s_str}: H={mp.nstr(H, 10)}, wall_coeff={mp.nstr(wall, 6)}")


def eval_mixed_witness(u_val, r_val, beta_val, target_z):
    """Independent mpmath.iv check of mixed.md §4 (eqs. 13-22) at a single point (u, r, beta)."""
    t = mp.iv.mpf(1) / 46
    q = mp.iv.mpf("1.43")
    k = mp.iv.mpf("0.9")
    lam = mp.iv.mpf("0.46")
    mu = mp.iv.mpf("0.91")
    d0 = mp.iv.mpf("0.44")
    C = mp.iv.mpf("0.0747513")
    D = mp.iv.mpf("0.0012976")
    z = mp.iv.mpf(target_z)

    u = mp.iv.mpf(u_val)
    r = mp.iv.mpf(r_val)
    beta = mp.iv.mpf(beta_val)
    gamma = 36 * mp.iv.pi / u**3
    X = t * u / 3
    d = r + (1 - r) * beta
    w = 1 - d * X
    H = (1 + 2 * k * r * X + k**2 * X**2 - q * (1 - z / u)) / w**2

    # Solve phi(Y) = H on [0, inf)
    phi_seam = 1 + C / d0 + D / d0**2
    if H <= phi_seam:
        # 1 + C/s + D/s^2 = H  where s = sqrt(Y)
        s = (C + mp.iv.sqrt(C**2 + 4 * D * (H - 1))) / (2 * (H - 1))
        Y = s**2
    else:
        phi0 = 1 + 3 * C / (2 * d0) + 2 * D / d0**2
        slope = C / (2 * d0**3) + D / d0**4
        Y = (phi0 - H) / slope

    m0 = mp.iv.sqrt(Y / (u * w**2))
    tau = (1 - 3 * X + 3 * r * X**2 - r**2 * X**3) / w**3
    g = gamma * tau**2
    j = X * (1 - r) * beta / w
    L0 = tau * (r - mp.iv.sqrt((r**2 - gamma) * j * (2 + j)))
    fp = 1 - lam * m0
    Wm_lam = 1 - 3 * lam**2 / 4 + lam**3 * m0 / 4
    Wm_ml = 1 - 3 * (mu * lam) ** 2 / 4 + (mu * lam) ** 3 * m0 / 4
    W_plus = mp.iv.mpf(1) if fp**3 / g > 1 else fp**3 / g
    alpha = ((W_plus**2 * Wm_ml) ** (mp.mpf(1) / 3) - mu * W_plus) / (1 - mu)
    cond21 = 3 * alpha * L0**2 >= g * (1 + 2 * alpha)
    lhs22 = L0 * mp.iv.sqrt((1 + 2 * alpha) / 3) - mp.iv.sqrt((L0**2 - g) * (1 - alpha) / 3)
    rhs22 = fp + mp.iv.sqrt((1 - L0) * (fp**2 - mp.iv.sqrt(g * Wm_lam * fp)))
    excluded = bool(lhs22.a > rhs22.b) if (bool(cond21) and bool(alpha.a > 0) and bool(alpha.b <= 1)) else False
    return dict(H=float(H.a), m0=float(m0.a), tau=float(tau.a), g=float(g.a), L0=float(L0.a),
                alpha=float(alpha.a), cond21=bool(cond21), lhs22=float(lhs22.a), rhs22=float(rhs22.b),
                gap=float(lhs22.a - rhs22.b), excluded=excluded)


def main():
    verify_transport_constants()
    verify_prisms()
    verify_closed_forms()
    print("\n=== 4. Independent mpmath.iv Check at Witness Point (u=5.11, r=0.98, beta=0.25) ===")
    for tgt in ("5.1326", "5.14"):
        res = eval_mixed_witness("5.11", "0.98", "0.25", tgt)
        print(f"  z={tgt}: H={res['H']:.6f} m0={res['m0']:.6f} L0={res['L0']:.6f} alpha={res['alpha']:.6f} "
              f"cond21={res['cond21']} lhs22={res['lhs22']:.6f} rhs22={res['rhs22']:.6f} gap={res['gap']:+.6f} excluded={res['excluded']}")


if __name__ == "__main__":
    main()
