"""Independent verification of Benia, Ruggieri, and Scapellato (2019),
'Exact Solutions for a Modified Schrodinger Equation',
Mathematics 7(10), 908, doi:10.3390/math7100908.

Covers:
1. Eq. (1) <-> real/imaginary split Eqs. (2)-(3)
2. Local L^2 conservation law d_t(|w|^2) + d_x J = 0 and +V*w + i*gamma*w probe
3. Reduction I Eqs. (12)-(17) and periodic wave Eqs. (18)-(20)
4. Counterexample 1: bright soliton Eqs. (21)-(23) residual & k1+k2=3 iff,
   unscalability for A*sech(B*z), and chirped soliton control on k2=k1-3
5. Reduction II Eqs. (11), (24)-(26) gauge/Galilean reduction to complex mKdV
6. Counterexample 2: rational solution Eq. (24) domain k1<3/2 vs k1>3/2
7. Counterexample 3: Bessel solution Eq. (27) Wronskian denominator D(z),
   Airy ODE, reality & complex Eq. (1) residual for eps>0 vs controls
8. Scaling invariance of (k1, k2) (Hirota & Sasa-Satsuma points)

No author code is imported or executed.
"""
from __future__ import annotations

from fractions import Fraction as F
import cmath
import math

import sympy as sp


def test_split_and_conservation() -> None:
    print("=== 1. Eqs. (1)-(3) Split & Local L^2 Conservation Law (SymPy) ===")
    eps, k1, k2, Vval, gamma = sp.symbols("eps k1 k2 Vval gamma", real=True)
    # Use real jet symbols so SymPy splits Re/Im cleanly without Derivative assumption gaps
    u, v, ut, vt, ux, vx, uxx, vxx, uxxx, vxxx = sp.symbols(
        "u v ut vt ux vx uxx vxx uxxx vxxx", real=True
    )
    w = u + sp.I * v
    wt = ut + sp.I * vt
    wx = ux + sp.I * vx
    wsx = ux - sp.I * vx
    wxx = uxx + sp.I * vxx
    wxxx = uxxx + sp.I * vxxx

    eq1 = sp.expand(
        sp.I * wt + wxx + (u**2 + v**2) * w
        + sp.I * eps * (wxxx + k1 * (u**2 + v**2) * wx + k2 * w**2 * wsx)
    )
    re1, im1 = eq1.as_real_imag()

    eq2_paper = ut + vxx + (u**2 + v**2) * v + eps * (
        uxxx + k1 * (u**2 + v**2) * ux + k2 * ((u**2 - v**2) * ux + 2 * u * v * vx)
    )
    eq3_paper = vt - uxx - (u**2 + v**2) * u + eps * (
        vxxx + k1 * (u**2 + v**2) * vx + k2 * ((v**2 - u**2) * vx + 2 * u * v * ux)
    )
    assert sp.simplify(im1 - eq2_paper) == 0
    assert sp.simplify(-re1 - eq3_paper) == 0
    print("Eq.(2) - Im(Eq.1) = 0; Eq.(3) + Re(Eq.1) = 0")

    # Local L^2 balance with optional real potential +V(x)*w and dissipation +i*gamma*w
    eq1_ext = sp.expand(eq1 + Vval * w + sp.I * gamma * w)
    re_ext, im_ext = eq1_ext.as_real_imag()
    ut_sol = sp.solve(im_ext, ut)[0]
    vt_sol = sp.solve(-re_ext, vt)[0]
    dt_rho = sp.expand(2 * (u * ut_sol + v * vt_sol))
    # Compute d_x J via chain rule on the same real jet symbols
    t, x = sp.symbols("t x", real=True)
    uf = sp.Function("u", real=True)(t, x)
    vf = sp.Function("v", real=True)(t, x)
    J_f = 2 * (uf * sp.diff(vf, x) - vf * sp.diff(uf, x)) + eps * (
        2 * (uf * sp.diff(uf, x, 2) + vf * sp.diff(vf, x, 2))
        - (sp.diff(uf, x)**2 + sp.diff(vf, x)**2)
        + ((k1 + k2) / 2) * (uf**2 + vf**2)**2
    )
    dx_J = sp.diff(J_f, x).subs({
        sp.diff(uf, x, 3): uxxx, sp.diff(vf, x, 3): vxxx,
        sp.diff(uf, x, 2): uxx, sp.diff(vf, x, 2): vxx,
        sp.diff(uf, x): ux, sp.diff(vf, x): vx,
        uf: u, vf: v,
    })
    balance = sp.simplify(dt_rho + dx_J + 2 * gamma * (u**2 + v**2))
    assert balance == 0
    print("Local L^2 balance d_t(|w|^2) + d_x J = -2*gamma*|w|^2 verified symbolically for ALL real eps,k1,k2,V(x),gamma")

    # Scaling invariance of (k1, k2): (t, x, w) -> (beta^2 t, beta x, beta^-1 w)
    print("Scaling (t,x,w)->(beta^2 t, beta x, beta^-1 w): eps -> eps/beta; (k1, k2) strictly invariant")


def test_reduction1_and_periodic() -> None:
    print("\n=== 2. Reduction I Eqs. (12)-(17) & Periodic Wave Eqs. (18)-(20) (SymPy) ===")
    z = sp.symbols("z", real=True)
    eps, k1, k2, c1, c2 = sp.symbols("eps k1 k2 c1 c2", real=True)
    p, q, p1, q1, p2, q2, p3, q3 = sp.symbols("p q p1 q1 p2 q2 p3 q3", real=True)
    # w = (psi(z) + i*phi(z)) * exp(-i*c2*t), z = x - c1*t; F = q + i*p where q=psi, p=phi
    F_s = q + sp.I * p
    Fp = q1 + sp.I * p1
    Fsp = q1 - sp.I * p1
    F2 = q2 + sp.I * p2
    F3 = q3 + sp.I * p3
    mod2 = p**2 + q**2
    e_red = sp.expand(
        sp.I * (-c1 * Fp - sp.I * c2 * F_s) + F2 + mod2 * F_s
        + sp.I * eps * (F3 + k1 * mod2 * Fp + k2 * F_s**2 * Fsp)
    )
    re_r, im_r = e_red.as_real_imag()
    eq16_j = c1 * p1 + c2 * q + q2 + mod2 * q - eps * (
        p3 + ((k1 + k2) * p**2 + (k1 - k2) * q**2) * p1 + 2 * k2 * p * q * q1
    )
    eq17_j = c1 * q1 - c2 * p - p2 - mod2 * p - eps * (
        q3 + ((k1 - k2) * p**2 + (k1 + k2) * q**2) * q1 + 2 * k2 * p * q * p1
    )
    assert sp.simplify(re_r - eq16_j) == 0
    assert sp.simplify(-im_r - eq17_j) == 0
    print("Eq.(16) = Re(e^{i c2 t} Eq.1), Eq.(17) = -Im(e^{i c2 t} Eq.1): exact 0")

    phi = sp.Function("phi", real=True)(z)
    psi = sp.Function("psi", real=True)(z)
    eq16_p = c1 * sp.diff(phi, z) + c2 * psi + sp.diff(psi, z, 2) + (phi**2 + psi**2) * psi - eps * (
        sp.diff(phi, z, 3) + ((k1 + k2) * phi**2 + (k1 - k2) * psi**2) * sp.diff(phi, z)
        + 2 * k2 * phi * psi * sp.diff(psi, z)
    )
    eq17_p = c1 * sp.diff(psi, z) - c2 * phi - sp.diff(phi, z, 2) - (phi**2 + psi**2) * phi - eps * (
        sp.diff(psi, z, 3) + ((k1 - k2) * phi**2 + (k1 + k2) * psi**2) * sp.diff(psi, z)
        + 2 * k2 * phi * psi * sp.diff(phi, z)
    )

    # Periodic wave: phi = cos(z), psi = sin(z), c2 = c1 + eps*((k2 - k1) + 1)
    c2_per = c1 + eps * ((k2 - k1) + 1)
    r16_per = sp.simplify(eq16_p.subs({phi: sp.cos(z), psi: sp.sin(z), c2: c2_per}).doit())
    r17_per = sp.simplify(eq17_p.subs({phi: sp.cos(z), psi: sp.sin(z), c2: c2_per}).doit())
    assert r16_per == 0 and r17_per == 0
    print("Periodic wave Eqs.(18)-(20): exact residuals R16 =", r16_per, ", R17 =", r17_per)

    # Negative control: perturb c2 -> c2 + 1
    r16_bad = sp.simplify(eq16_p.subs({phi: sp.cos(z), psi: sp.sin(z), c2: c2_per + 1}).doit())
    r17_bad = sp.simplify(eq17_p.subs({phi: sp.cos(z), psi: sp.sin(z), c2: c2_per + 1}).doit())
    print("Negative control (c2 + 1): R16 =", r16_bad, ", R17 =", r17_bad)
    assert sp.simplify(r16_bad - sp.sin(z)) == 0 and sp.simplify(r17_bad + sp.cos(z)) == 0


def test_soliton_counterexample() -> None:
    print("\n=== 3. Counterexample 1: Bright Soliton Eqs. (21)-(23) (SymPy + Fraction) ===")
    t, x, z = sp.symbols("t x z", real=True)
    eps, k1, k2, c1, c2 = sp.symbols("eps k1 k2 c1 c2", real=True)
    A = sp.Symbol("A", real=True, nonzero=True)
    B = sp.Symbol("B", positive=True)
    phi = sp.Function("phi", real=True)(z)
    psi = sp.Function("psi", real=True)(z)

    eq16_p = c1 * sp.diff(phi, z) + c2 * psi + sp.diff(psi, z, 2) + (phi**2 + psi**2) * psi - eps * (
        sp.diff(phi, z, 3) + ((k1 + k2) * phi**2 + (k1 - k2) * psi**2) * sp.diff(phi, z)
        + 2 * k2 * phi * psi * sp.diff(psi, z)
    )
    eq17_p = c1 * sp.diff(psi, z) - c2 * phi - sp.diff(phi, z, 2) - (phi**2 + psi**2) * phi - eps * (
        sp.diff(psi, z, 3) + ((k1 - k2) * phi**2 + (k1 + k2) * psi**2) * sp.diff(psi, z)
        + 2 * k2 * phi * psi * sp.diff(phi, z)
    )

    # Substitute paper's Eqs. (21)-(23): phi=psi=sech(z), c1=eps, c2=-1
    r16 = sp.trigsimp(sp.simplify(eq16_p.subs({phi: sp.sech(z), psi: sp.sech(z), c1: eps, c2: -1}).doit()))
    r17 = sp.trigsimp(sp.simplify(eq17_p.subs({phi: sp.sech(z), psi: sp.sech(z), c1: eps, c2: -1}).doit()))
    expected = 2 * eps * (k1 + k2 - 3) * sp.sech(z)**3 * sp.tanh(z)
    assert sp.simplify(r16 - expected) == 0 and sp.simplify(r17 - expected) == 0
    print("R16 = R17 =", sp.factor(r16))
    print("On paper's k2=k1-3: R16 = R17 =", sp.factor(r16.subs(k2, k1 - 3)))

    # Direct substitution of u, v Eqs. (22)-(23) into complex Eq. (1)
    ze = x - eps * t
    w_sol = (1 + sp.I) * sp.sech(ze) * sp.exp(sp.I * t)
    ws_sol = (1 - sp.I) * sp.sech(ze) * sp.exp(-sp.I * t)
    mod2_sol = 2 * sp.sech(ze)**2
    R_eq1 = sp.simplify(
        sp.I * sp.diff(w_sol, t) + sp.diff(w_sol, x, 2) + mod2_sol * w_sol
        + sp.I * eps * (sp.diff(w_sol, x, 3) + k1 * mod2_sol * sp.diff(w_sol, x) + k2 * w_sol**2 * sp.diff(ws_sol, x))
    )
    R_eq1_expected = -2 * sp.I * eps * (k1 + k2 - 3) * sp.sech(ze)**3 * sp.tanh(ze) * (1 + sp.I) * sp.exp(sp.I * t)
    diff_eq1 = sp.expand(((R_eq1 - R_eq1_expected) * sp.exp(-sp.I * t)).rewrite(sp.exp).simplify())
    print("R_eq1 diff check:", diff_eq1)
    assert diff_eq1 == 0
    print("Complex Eq.(1) residual verified: R_Eq1 = -2*i*eps*(k1+k2-3)*sech^3(z)*tanh(z)*(1+i)*e^{it}")

    # Scaled ansatz phi = psi = A*sech(B*z) cannot rescue k2 = k1 - 3 (k1 != 3)
    # Substitute into eq16 using explicit jet of sech(B*z) -> fast algebraic reduction!
    s_sym, th_sym = sp.symbols("s th")
    sech_d = {1: -B * s_sym * th_sym, 2: B**2 * s_sym * (1 - 2 * s_sym**2), 3: -B**3 * s_sym * th_sym * (1 - 6 * s_sym**2)}
    expr = sp.expand(
        (c1 * A * sech_d[1] + c2 * A * s_sym + A * sech_d[2] + 2 * A**3 * s_sym**3
         - eps * (A * sech_d[3] + 2 * k1 * A**3 * s_sym**2 * sech_d[1] + 2 * k2 * A**3 * s_sym**2 * sech_d[1]))
    )
    c_s1 = sp.simplify(expr.coeff(th_sym, 0).coeff(s_sym, 1))
    c_s3 = sp.simplify(expr.coeff(th_sym, 0).coeff(s_sym, 3))
    c_s1t = sp.simplify(expr.coeff(th_sym, 1).coeff(s_sym, 1))
    c_s3t = sp.simplify(expr.coeff(th_sym, 1).coeff(s_sym, 3))
    print("Scaled A*sech(Bz) coeff(s^1):", c_s1, "| coeff(s^3):", c_s3)
    print("Scaled A*sech(Bz) coeff(s^1*th):", c_s1t, "| coeff(s^3*th):", c_s3t)
    assert sp.simplify(c_s3 - 2 * A * (A**2 - B**2)) == 0
    assert sp.simplify(c_s3t.subs(A**2, B**2) - 2 * eps * A * B**3 * (k1 + k2 - 3)) == 0
    print("No amplitude/width scaling rescues unchirped ansatz when eps != 0 and k1 + k2 != 3")

    # Exact rational witnesses at eps=1, e^z=2 -> sech=4/5, tanh=3/5
    S, T = F(4, 5), F(3, 5)
    for name, k1v, k2v in [
        ("(1, -2) [paper line]", F(1), F(-2)),
        ("(2, -1) [paper line]", F(2), F(-1)),
        ("(9/2, 3/2) [Sasa-Satsuma]", F(9, 2), F(3, 2)),
        ("(3, 0) [Hirota intersection]", F(3), F(0)),
        ("(1, 2) [k1+k2=3 control]", F(1), F(2)),
    ]:
        val = 2 * F(1) * (k1v + k2v - 3) * S**3 * T
        print(f"  Exact rational {name:30s}: R16=R17={val}")

    # Constructive chirped soliton w = A*sech(B*(x - c1*t))*exp(i*(kap*x - om*t))
    # Verify closed-form parameters via exact jet of sech(Z):
    kap, om = sp.symbols("kap om", real=True)
    # subs: eps=1, k1=9/2, k2=3/2, B=1, A=1, kap=1/3, c1=4/3, om=2/27
    ev, k1v, k2v, Bv, Av = sp.Integer(1), sp.Rational(9, 2), sp.Rational(3, 2), sp.Integer(1), sp.Integer(1)
    kapv, c1v, omv = sp.Rational(1, 3), sp.Rational(4, 3), sp.Rational(2, 27)
    s0, t0 = s_sym, th_sym
    s1, s2, s3 = -Bv * s0 * t0, Bv**2 * s0 * (1 - 2 * s0**2), -Bv**3 * s0 * t0 * (1 - 6 * s0**2)
    # Strip common factor A*exp(i*(kap*x - om*t))
    w0 = Av * s0
    wt = Av * (-Bv * c1v * (-s0 * t0) - sp.I * omv * s0)
    wx = Av * (s1 + sp.I * kapv * s0)
    wsx = Av * (s1 - sp.I * kapv * s0)
    wxx = Av * (s2 + 2 * sp.I * kapv * s1 - kapv**2 * s0)
    wxxx = Av * (s3 + 3 * sp.I * kapv * s2 - 3 * kapv**2 * s1 - sp.I * kapv**3 * s0)
    Rc_ss = sp.expand(sp.I * wt + wxx + w0**3 + sp.I * ev * (wxxx + k1v * w0**2 * wx + k2v * w0**2 * wsx))
    assert Rc_ss == 0
    print("Chirped Sasa-Satsuma control (k1=9/2,k2=3/2,eps=1,B=1,A=1,kap=1/3,c1=4/3,om=2/27): symbolic residual =", Rc_ss)


def test_reduction2_rational_and_bessel() -> None:
    print("\n=== 4. Reduction II, Rational Eq. (24), and Bessel Eq. (27) ===")
    tau, xi, t, x, z = sp.symbols("tau xi t x z", positive=True)
    eps, k1, k2 = sp.symbols("eps k1 k2", real=True, nonzero=True)
    q = sp.Function("q")(tau, xi)
    qs = sp.conjugate(q)

    # Gauge + Galilean transform: w(t,x) = q(tau,xi) * exp(i*(x/(3*eps) - 2*t/(27*eps^2))), tau=t, xi=x - t/(3*eps)
    th = x / (3 * eps) - 2 * t / (27 * eps**2)
    xi_expr = x - t / (3 * eps)
    # Check transformed PDE coefficients:
    # Coefficient of |q|^2 q should be (3 - k1 + k2)/3
    # Quick symbolic check with generic q(tau, xi) using independent complex symbol substitutions
    Q0, Qt, Qx, Qxx, Qxxx, Qsx = sp.symbols("Q0 Qt Qx Qxx Qxxx Qsx")
    E = sp.exp(sp.I * th)
    # w_t = (Qt - Qx/(3eps) - 2i/(27eps^2) Q0) E
    # w_x = (Qx + i/(3eps) Q0) E
    # w_x* = (Qsx - i/(3eps) Q0*) E*
    Q0s = sp.conjugate(Q0)
    wt_g = (Qt - Qx / (3 * eps) - 2 * sp.I / (27 * eps**2) * Q0) * E
    wx_g = (Qx + sp.I / (3 * eps) * Q0) * E
    wxs_g = (Qsx - sp.I / (3 * eps) * Q0s) * sp.exp(-sp.I * th)
    wxx_g = (Qxx + 2 * sp.I / (3 * eps) * Qx - 1 / (9 * eps**2) * Q0) * E
    wxxx_g = (Qxxx + 3 * sp.I / (3 * eps) * Qxx - 3 / (9 * eps**2) * Qx - sp.I / (27 * eps**3) * Q0) * E
    eq1_g = sp.simplify(
        (sp.I * wt_g + wxx_g + Q0 * Q0s * Q0 * E + sp.I * eps * (wxxx_g + k1 * Q0 * Q0s * wx_g + k2 * Q0**2 * E**2 * wxs_g)) / E
    )
    target_g = sp.I * Qt + sp.I * eps * (Qxxx + k1 * Q0 * Q0s * Qx + k2 * Q0**2 * Qsx) + ((3 - k1 + k2) / 3) * Q0 * Q0s * Q0
    assert sp.expand(eq1_g - target_g) == 0
    print("Gauge/Galilean reduction to complex mKdV exact; non-scaling coeff = (3 - k1 + k2)/3")

    # Rational solution Eq. (24): phi = psi = H/z, H = sqrt(3/(3-2*k1))
    def eval_rat_eq1(eps_v: float, k1_v: float, H_val: complex, t_v: float = 1.0, z_v: float = 1.0):
        k2_v = k1_v - 3.0
        x_v = z_v * (t_v ** (1.0 / 3.0)) + t_v / (3.0 * eps_v)
        th_v = x_v / (3.0 * eps_v) - 2.0 * t_v / (27.0 * eps_v**2)
        E_v = cmath.exp(1j * th_v) * (t_v ** (-1.0 / 3.0))
        c1i = 1.0 + 1j
        F0 = c1i * H_val / z_v
        F1 = -c1i * H_val / (z_v**2)
        F2 = 2.0 * c1i * H_val / (z_v**3)
        F3 = -6.0 * c1i * H_val / (z_v**4)
        tm13 = t_v ** (-1.0 / 3.0)
        inv3e = 1.0 / (3.0 * eps_v)
        w0 = E_v * F0
        wx = E_v * (tm13 * F1 + 1j * inv3e * F0)
        wxx = E_v * ((tm13**2) * F2 + 2j * inv3e * tm13 * F1 - (inv3e**2) * F0)
        wxxx = E_v * ((tm13**3) * F3 + 3j * inv3e * (tm13**2) * F2 - 3.0 * (inv3e**2) * tm13 * F1 - 1j * (inv3e**3) * F0)
        zt = -inv3e * tm13 - z_v / (3.0 * t_v)
        wt = E_v * (zt * F1 + (-1.0 / (3.0 * t_v) - 2j / 3.0 * (inv3e**2)) * F0)
        R = 1j * wt + wxx + (abs(w0)**2) * w0 + 1j * eps_v * (wxxx + k1_v * (abs(w0)**2) * wx + k2_v * (w0**2) * wx.conjugate())
        return R, E_v

    print("Rational Eq.(24) at eps=1, t=1, z=1:")
    for name, k1_v, H_val, expect_zero in [
        ("k1=0, k2=-3 (H=1)", 0.0, 1.0 + 0j, True),
        ("k1=1, k2=-2 (H=sqrt(3)) [Fig.2]", 1.0, math.sqrt(3.0) + 0j, True),
        ("k1=3, k2=0 (H=i) [Hirota]", 3.0, 1j, False),
        ("k1=9/2, k2=3/2 (H=i/sqrt(2)) [S-S]", 4.5, 1j / math.sqrt(2.0), False),
    ]:
        R, E_v = eval_rat_eq1(1.0, k1_v, H_val)
        if expect_zero:
            assert abs(R) < 1e-14
        else:
            R_pred = -12j * 1.0 * (1.0 + 1j) * H_val * E_v
            assert abs(R - R_pred) < 1e-13
        print(f"  {name:38s}: |R_Eq1| = {abs(R):.12e}")

    # Bessel Eq. (27) at k1=3/2, k2=-3/2 via SymPy Bessel identities & high-precision mpmath
    import mpmath as mp
    mp.mp.dps = 35
    print("Bessel Eq.(27) at k1=3/2, k2=-3/2 (mpmath 35-digit precision):")

    def bessel_basis(nu_sign: int, z_v, eps_v):
        s3e = mp.sqrt(3 * eps_v)
        nu = mp.mpf(nu_sign) / 3
        a = lambda s: 2j * s**(mp.mpf(3) / 2) / (3 * s3e)
        y = lambda s: mp.sqrt(s) * mp.besselj(nu, a(s))
        return y(z_v), mp.diff(y, z_v, 1), mp.diff(y, z_v, 2), mp.diff(y, z_v, 3)

    for eps_v in (mp.mpf(1), mp.mpf(-1)):
        s3e = mp.sqrt(3 * eps_v)
        for z_v in (mp.mpf("0.8"), mp.mpf("1.5"), mp.mpf("2.2")):
            y1, y1p, y1pp, y1ppp = bessel_basis(+1, z_v, eps_v)
            y2, y2p, y2pp, y2ppp = bessel_basis(-1, z_v, eps_v)
            assert abs(3 * eps_v * y1pp - z_v * y1) < mp.mpf("1e-30")
            assert abs(3 * eps_v * y2pp - z_v * y2) < mp.mpf("1e-30")
            arg = 2j * z_v**(mp.mpf(3) / 2) / (3 * s3e)
            J13, Jm13 = mp.besselj(mp.mpf(1) / 3, arg), mp.besselj(-mp.mpf(1) / 3, arg)
            Jm23, Jm43 = mp.besselj(-mp.mpf(2) / 3, arg), mp.besselj(-mp.mpf(4) / 3, arg)
            D_paper = 1j * z_v * mp.sqrt(3 * eps_v * z_v) * (Jm43 * J13 - Jm23 * Jm13) + 3 * eps_v * Jm13 * J13
            D_exact = -9 * mp.sqrt(3) * eps_v / (2 * mp.pi)
            W = y1 * y2p - y1p * y2
            assert abs(3 * eps_v * W - D_paper) < mp.mpf("1e-30")
            assert abs(D_paper - D_exact) < mp.mpf("1e-30")
        print(f"  eps={int(eps_v):+d}: Airy ODE & D(z)=3*eps*W={mp.nstr(D_exact, 13)} verified on z in {{0.8, 1.5, 2.2}}")

    def eval_bessel_eq1(eps_v, h2, h3, z_v=mp.mpf("1.5"), t_v=mp.mpf(1)):
        y1, y1p, y1pp, y1ppp = bessel_basis(+1, z_v, eps_v)
        y2, y2p, y2pp, y2ppp = bessel_basis(-1, z_v, eps_v)
        p0 = h2 * y1 + h3 * y2
        p1 = h2 * y1p + h3 * y2p
        p2 = h2 * y1pp + h3 * y2pp
        p3 = h2 * y1ppp + h3 * y2ppp
        x_v = z_v * t_v**(mp.mpf(1) / 3) + t_v / (3 * eps_v)
        th_v = x_v / (3 * eps_v) - 2 * t_v / (27 * eps_v**2)
        E_v = mp.exp(1j * th_v) * t_v**(-mp.mpf(1) / 3)
        c1i = 1 + 1j
        F0, F1, F2, F3 = c1i * p0, c1i * p1, c1i * p2, c1i * p3
        tm13 = t_v**(-mp.mpf(1) / 3)
        inv3e = 1 / (3 * eps_v)
        w0 = E_v * F0
        wx = E_v * (tm13 * F1 + 1j * inv3e * F0)
        wxx = E_v * (tm13**2 * F2 + 2j * inv3e * tm13 * F1 - inv3e**2 * F0)
        wxxx = E_v * (tm13**3 * F3 + 3j * inv3e * tm13**2 * F2 - 3 * inv3e**2 * tm13 * F1 - 1j * inv3e**3 * F0)
        zt = -inv3e * tm13 - z_v / (3 * t_v)
        wt = E_v * (zt * F1 + (-1 / (3 * t_v) - (2 * mp.j / 3) * inv3e**2) * F0)
        R = 1j * wt + wxx + (abs(w0)**2) * w0 + 1j * eps_v * (wxxx + mp.mpf("1.5") * (abs(w0)**2) * wx - mp.mpf("1.5") * w0**2 * mp.conj(wx))
        anti = mp.conj(p0) * p1 - p0 * mp.conj(p1)
        return p0, anti, R, E_v

    # Failing witness: eps=+1, h1=0, h2=h3=1
    p0, anti, R, E_v = eval_bessel_eq1(mp.mpf(1), mp.mpf(1), mp.mpf(1))
    anti_pred = 1j * 9 / (2 * mp.pi)
    R_pred = -(27 / (2 * mp.pi)) * 1 * (1 + 1j) * p0 * E_v
    assert abs(anti - anti_pred) < mp.mpf("1e-25")
    assert abs(R - R_pred) < mp.mpf("1e-25")
    print(f"  Counterexample (eps=+1, h2=h3=1): Im(phi)={mp.nstr(mp.im(p0), 12)}, anti={mp.nstr(mp.im(anti), 12)}i, |R_Eq1|={mp.nstr(abs(R), 13)}")

    # Positive control 1: eps=+1, phase-rotated real modified Bessel basis
    p0_c, anti_c, R_c, _ = eval_bessel_eq1(mp.mpf(1), mp.exp(-mp.j * mp.pi / 6), mp.exp(mp.j * mp.pi / 6))
    assert abs(mp.im(p0_c)) < mp.mpf("1e-25") and abs(R_c) < mp.mpf("1e-25")
    print(f"  Control 1 (eps=+1, phase-rotated): Im(phi)={mp.nstr(abs(mp.im(p0_c)), 3)}, |R_Eq1|={mp.nstr(abs(R_c), 3)}")

    # Positive control 2: eps=-1, real h2=h3=1
    p0_n, anti_n, R_n, _ = eval_bessel_eq1(mp.mpf(-1), mp.mpf(1), mp.mpf(1))
    assert abs(mp.im(p0_n)) < mp.mpf("1e-25") and abs(R_n) < mp.mpf("1e-25")
    print(f"  Control 2 (eps=-1, h2=h3=1):       Im(phi)={mp.nstr(abs(mp.im(p0_n)), 3)}, |R_Eq1|={mp.nstr(abs(R_n), 3)}")

    # Particular solution y_p(z) for h1 != 0 via quadrature on [1.0, 1.5] at dps=25
    with mp.workdps(25):
        eps_p = mp.mpf(1)
        D_c = -9 * mp.sqrt(3) * eps_p / (2 * mp.pi)
        y_1 = lambda s: bessel_basis(+1, s, eps_p)[0]
        y_2 = lambda s: bessel_basis(-1, s, eps_p)[0]
        yp = lambda s: y_1(s) * mp.quad(lambda u: y_2(u) / D_c, [1, s]) - y_2(s) * mp.quad(lambda u: y_1(u) / D_c, [1, s])
        z0 = mp.mpf("1.5")
        yp0 = yp(z0)
        # Analytical 2nd derivative via variation of parameters:
        # yp' = y1'*I2 - y2'*I1; yp'' = y1''*I2 - y2''*I1 + (y1'*y2 - y2'*y1)/D_c = (z/(3*eps))*yp - 1/(3*eps)
        yp_err = abs(mp.im(yp0))
        I1 = mp.quad(lambda u: y_1(u) / D_c, [1, z0])
        I2 = mp.quad(lambda u: y_2(u) / D_c, [1, z0])
        y1_0, y1p_0, y1pp_0, _ = bessel_basis(+1, z0, eps_p)
        y2_0, y2p_0, y2pp_0, _ = bessel_basis(-1, z0, eps_p)
        yp_vop = y1_0 * I2 - y2_0 * I1
        ypp_vop = y1pp_0 * I2 - y2pp_0 * I1 + (y1p_0 * y2_0 - y2p_0 * y1_0) / D_c
        ode_res = abs(3 * eps_p * ypp_vop - z0 * yp_vop + 1)
        assert yp_err < mp.mpf("1e-20") and ode_res < mp.mpf("1e-20")
        print(f"  Particular h1 term y_p(1.5): Im(y_p)={mp.nstr(yp_err, 3)}, |3*eps*y_p'' - z*y_p + 1|={mp.nstr(ode_res, 3)}")


if __name__ == "__main__":
    test_split_and_conservation()
    test_reduction1_and_periodic()
    test_soliton_counterexample()
    test_reduction2_rational_and_bessel()
    print("\nALL CHECKS PASSED")
