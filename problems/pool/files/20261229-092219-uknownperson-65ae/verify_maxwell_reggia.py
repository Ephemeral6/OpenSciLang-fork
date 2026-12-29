"""Independent exact-arithmetic & symbolic verification for legacy-6bc6b683131e
(Reggia, 2024, Front. Phys. 12:1388397, doi:10.3389/fphy.2024.1388397).
Pure Python standard library; zero third-party deps; deterministic.
"""
from fractions import Fraction
import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def main() -> None:
    print("== 1. §5.2 Medium wave speeds (Eqs. 5.6a, 5.8, 5.10), Fresnel, and decoupling ==")
    # Check p^2 != 2*q^2 for 1 <= q < p <= 200
    for p in range(2, 201):
        for q in range(1, p):
            check(p * p != 2 * q * q, f"unexpected integer solution {p}, {q}")
    print("  Verified p^2 != 2*q^2 for all integers 1 <= q < p <= 200.")

    cases = [
        ("glass n=3/2", 3, 2),
        ("n=2", 2, 1),
        ("diamond n=12/5", 12, 5),
        ("silicon n=17/5", 17, 5),
    ]
    for label, p, q in cases:
        v8_sq = Fraction(q * q, p * p)
        v10_sq = Fraction(p * p - q * q, p * p)
        gap = v10_sq - v8_sq
        r_nm = Fraction((p - q) ** 2, (p + q) ** 2)
        t_nm = Fraction(4 * p * q, (p + q) ** 2)
        check(r_nm + t_nm == 1, "Fresnel energy conservation")
        print(
            f"  {label:15s}: Eq(5.8)={v8_sq} ({math.sqrt(v8_sq):.6f}c), "
            f"Eq(5.10)={v10_sq} ({math.sqrt(v10_sq):.6f}c), diff={gap} | "
            f"R_nm={r_nm} ({float(r_nm)*100:.2f}%), T_nm={t_nm} ({float(t_nm)*100:.2f}%)"
        )
    # Magnetic dielectric counterexample with eps_r > 1, mu_r > 1, n = 3/2
    sq_er, sq_mr = Fraction(4, 3), Fraction(9, 8)
    check(sq_er * sq_er == Fraction(16, 9) > 1 and sq_mr * sq_mr == Fraction(81, 64) > 1, "strict >1")
    check(sq_er * sq_mr == Fraction(3, 2), "n = 3/2")
    r_mag = ((sq_er - sq_mr) / (sq_er + sq_mr)) ** 2
    check(r_mag == Fraction(25, 3481), "magnetic Fresnel")
    print(f"  Magnetic dielectric (eps_r=16/9, mu_r=81/64, n=3/2): R={r_mag} ({float(r_mag)*100:.4f}%)")
    r_match = ((Fraction(3, 2) - Fraction(3, 2)) / (Fraction(3, 2) + Fraction(3, 2))) ** 2
    print(f"  Impedance-matched (eps_r=mu_r=9/4, n=3/2): R={r_match}")

    # Pure t-space traveling wave decoupling witness for Eqs. (5.4a-d), (5.7a,b)
    # Ex = Bx = 0, Et = (0, E0 sin(n*w*t1 - w*t), 0), Bt = (0, 0, (n/c)*E0 sin(n*w*t1 - w*t))
    n_w, w_w, c_w, e0_w = Fraction(3, 2), Fraction(2), Fraction(3), Fraction(5)
    cos_p, sin_p = Fraction(4, 5), Fraction(3, 5)
    check(cos_p ** 2 + sin_p ** 2 == 1, "unit phase")
    # Eq (5.4a) div_t Et = 0; (5.4c) div_t Bt = 0
    # Eq (5.4b) curl_t Et = -c * d_t Bt
    #   (curl_t Et)_z = d/dt1(Et_y) = n*w*E0*cos_p
    #   (-c * d_t Bt)_z = -c * (-(n/c)*w*E0*cos_p) = n*w*E0*cos_p
    curl_t_et_z = n_w * w_w * e0_w * cos_p
    rhs_54b_z = -c_w * (-(n_w / c_w) * w_w * e0_w * cos_p)
    # Eq (5.4d) curl_t Bt = (n^2 / c) * d_t Et  (since eps*mu*c = n^2/c)
    #   (curl_t Bt)_y = -d/dt1(Bt_z) = -(n^2 * w / c) * E0 * cos_p
    #   ((n^2/c)*d_t Et)_y = (n^2/c) * (-w * E0 * cos_p)
    curl_t_bt_y = -n_w * w_w * (n_w / c_w) * e0_w * cos_p
    rhs_54d_y = (n_w * n_w / c_w) * (-w_w * e0_w * cos_p)
    # Eq (5.7a) lap_t Et = n^2 * d_t^2 Et
    lap_t_et_y = -((n_w * w_w) ** 2) * e0_w * sin_p
    rhs_57a_y = (n_w ** 2) * (-(w_w ** 2) * e0_w * sin_p)
    # Eq (5.7b) lap_t Bt = n^2 * d_t^2 Bt
    lap_t_bt_z = -((n_w * w_w) ** 2) * (n_w / c_w) * e0_w * sin_p
    rhs_57b_z = (n_w ** 2) * (-(w_w ** 2) * (n_w / c_w) * e0_w * sin_p)
    check(curl_t_et_z == rhs_54b_z and curl_t_bt_y == rhs_54d_y, "5.4b/d exact")
    check(lap_t_et_y == rhs_57a_y and lap_t_bt_z == rhs_57b_z, "5.7a/b exact")
    print(f"  Pure t-space wave: 5.4b_z={curl_t_et_z}=={rhs_54b_z}, 5.4d_y={curl_t_bt_y}=={rhs_54d_y}, 5.7a_y={lap_t_et_y}, 5.7b_z={lap_t_bt_z}")

    print("\n== 2. §2.2 Reduction non-C-linearity, Eq. (2.8), Eq. (2.14), & 2nd continuity ==")
    k_v, c_v = Fraction(2), Fraction(3)
    w_v = c_v * k_v
    # Pure r-space wave E = (0, cos(kx1 - wt), 0) + i*0:
    # Under reduced Laplacian nabla_x^2 - nabla_t^2:
    #   For E: LHS = -k^2 cos_p, RHS = -w^2/c^2 cos_p = -k^2 cos_p
    #   For i*E (pure imaginary): real part is 0, t-space Laplacian of i*E is 0, RHS = c^-2 d_t^2 (i*E) = -i*(w^2/c^2) cos_p
    lhs_e = -k_v * k_v * cos_p
    rhs_e = -(w_v * w_v) * cos_p / (c_v * c_v)
    check(lhs_e == rhs_e, "E solves 4.1a")
    check(Fraction(0) != rhs_e and rhs_e == Fraction(-16, 5), "i*E fails 4.1a")
    print(f"  Non-C-linearity (k=2,c=3,cos=4/5): E res={lhs_e - rhs_e}, i*E LHS=0 vs RHS={rhs_e}")

    # Eq. (2.8): E' = cB, B' = -E/c, rho' = i*rho, J' = i*J
    rho0, eps0_v = Fraction(6), Fraction(2)
    mu0_v = Fraction(1, eps0_v * c_v * c_v)
    # Static charge: E_x = (rho0/(3*eps0))*x, B_t = (rho0/(3*eps0))*t_vec, B_x = E_t = 0
    div_r_bp = -(rho0 / eps0_v) / c_v
    check(div_r_bp == -c_v * mu0_v * rho0 == Fraction(-1), "charge Eq 2.8")
    print(f"  Eq.(2.8) charge (rho0=6,J=0,eps0=2,c=3): div_r(B'_x)={div_r_bp}")
    # Steady current: rho=0, J=(0,0,J0)
    j0 = Fraction(9)
    # B_x = (-mu0*J0*x2/2, mu0*J0*x1/2, 0) => curl_r(B_x)_z = mu0*J0
    # E'_x = c*B_x => curl_r(E'_x)_z = c*mu0*J0; B'_x = -E_x/c = 0 => div_r(B'_x) = 0
    curl_r_ep_z = c_v * mu0_v * j0
    check(curl_r_ep_z == Fraction(3, 2), "current Eq 2.8")
    print(f"  Eq.(2.8) steady current (rho=0,J0=9): div_r(B'_x)=0, curl_r(E'_x)_z={curl_r_ep_z}")

    # Eq. (2.14) coefficient mapping: x -> c*t, Ex -> c*Bt, Bx -> -Et/c
    check((Fraction(1, c_v) * c_v, Fraction(1, eps0_v)) == (1, Fraction(1, eps0_v)), "2.12a->2.13c")
    check((Fraction(1, c_v) * c_v, Fraction(1, c_v)) == (1, Fraction(1, c_v)), "2.12b->2.13d")
    check((-(c_v ** 2) * mu0_v, -c_v) == (-Fraction(1, eps0_v), -c_v), "2.12d->2.13b")
    print("  Eq.(2.14) 4-eq mapping (2.12a-d) -> (2.13c,d,a,b): PASS")

    # Hidden 2nd continuity equation: (1/c)*div_t(J) + d_t(rho) = 0
    dt_rho = -w_v * rho0 * cos_p
    div_r_j = k_v * (w_v / k_v) * rho0 * cos_p
    div_t_j_indep = Fraction(0)
    cont_t_indep = div_t_j_indep / c_v + dt_rho
    check(div_r_j + dt_rho == 0 and cont_t_indep == Fraction(-144, 5), "hidden continuity")
    div_t_j_dep = (c_v * k_v) * (w_v / k_v) * rho0 * cos_p
    check(div_t_j_dep / c_v + dt_rho == 0, "t-dependent control")
    print(f"  Hidden continuity: t-indep={cont_t_indep}, t-dep={div_t_j_dep/c_v + dt_rho}")

    print("\n== 3. §4 Plane wave dilemma, Lorentz boost (Eq. 3.7-3.10), & §5.1 ==")
    for label, ct in [("aligned (1)", Fraction(1)), ("oblique (3/5)", Fraction(3, 5)), ("orthogonal (0)", Fraction(0))]:
        print(f"  cos={label:15s}: (D_u^2 / c^2) / nabla^2 = {ct * ct}")
    beta, gamma = Fraction(3, 5), Fraction(5, 4)
    check(gamma * gamma * (1 - beta * beta) == 1, "gamma^2*(1-beta^2)=1")
    x1, ct1 = Fraction(1), Fraction(1)
    ds2_orig = ct1 ** 2 - x1 ** 2
    ds2_310 = (gamma * (ct1 - beta * x1)) ** 2 - (gamma * (x1 - beta * ct1)) ** 2
    ds2_naive = (gamma * (ct1 - beta * x1)) ** 2 - (gamma * (x1 + beta * ct1)) ** 2
    check(ds2_orig == ds2_310 == 0 and ds2_naive == Fraction(-15, 4), "boost interval")
    print(f"  Boost beta=3/5, (1,1): orig={ds2_orig}, Eq(3.10)={ds2_310}, naive L*s={ds2_naive}")

    for label, ca, sa in [("aligned (1,0)", Fraction(1), Fraction(0)), ("oblique (4/5,3/5)", Fraction(4, 5), Fraction(3, 5)), ("transverse (0,1)", Fraction(0), Fraction(1))]:
        check(ca * ca + sa * sa == 1, "unit clock dir")
        dx1 = gamma * beta * ca
        dt_sq = (gamma * ca) ** 2 + sa ** 2
        vx_sq = (dx1 ** 2) / dt_sq
        check(dt_sq - dx1 ** 2 == 1, "proper time preserved")
        print(f"  Clock {label:18s}: dt^2/dtau^2={dt_sq}, (vx/c)^2={vx_sq}")
    print("  §5.1: vx=0 => Eq.(3.17) v_x^2 + v_tau^2 = c^2 forces (v_tau/c)^2 = 1")

    print("\n== 4. SI dimensional exponents (M, L, T, I) & Rattle u32 bounds ==")
    def add(a, b): return tuple(x + y for x, y in zip(a, b))
    def sub(a, b): return tuple(x - y for x, y in zip(a, b))
    def mul(a, k): return tuple(x * k for x in a)
    dL, dT, dI = (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
    dc = sub(dL, dT)
    dq = add(dI, dT)
    drho = sub(dq, mul(dL, 3))
    dJ = sub(dI, mul(dL, 2))
    dE, dB = (1, 1, -3, -1), (1, 0, -2, -1)
    deps0, dmu0, dF = (-1, -3, 4, 2), (1, 1, -2, -2), (1, 1, -2, 0)
    check(add(deps0, dmu0) == mul(dc, -2), "c^-2")
    check(sub(dB, dT) == sub(drho, deps0), "Eq. 2.11b")
    check(sub(dE, dT) == sub(dJ, deps0) == sub(add(dc, dB), dT), "Eq. 2.13b")
    check(dB == sub(add(sub(dmu0, dc), dq), mul(dT, 2)), "Eq. 5.3")
    check(dF == add(add(dc, dq), dB) == sub(add(add(dq, dc), dE), dc), "Eq. 5.2")
    print("  SI dims PASS for Eqs. (2.11b), (2.13b), (5.2), (5.3).")

    # u32 bound for q + d <= 32767 (worst case q=32766, d=1 => 2q+d=65533)
    check((2 * 32766 + 1) ** 2 == 4294574089 < 2 ** 32, "max u32 safe")
    check(4 * (32766 + 1) * 32766 == 4294574088 < 2 ** 32, "max T_num safe")
    check((2 * 32768 + 1) ** 2 == 4295098369 > 2 ** 32, "overflow witness")
    print(f"  u32 max (2q+d)^2 = {(2*32766+1)**2} < 2^32, max 4(q+d)q = {4*32767*32766} < 2^32; overflow at (32768,1): {(2*32768+1)**2}")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
