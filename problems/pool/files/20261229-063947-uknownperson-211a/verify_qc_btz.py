"""Independent symbolic SymPy + exact Fraction audit of Emparan & Tomasevic
(JHEP 06 (2020) 038, arXiv:2002.02083v2), Eqs. (3.1)-(3.8).

Checks:
1. Full symbolic 3D Christoffel symbols, Ricci tensor, Ricci scalar,
   Kretschmann scalar, and Einstein tensor for the qc-BTZ metric Eq. (3.2).
2. Exact mixed stress tensor <T^mu_nu> confirming the printed Eq. (3.3)
   swaps delta^mu_phi delta^t_nu to delta^mu_t delta^phi_nu.
3. All five failure diagnostics on the literal printed Eq. (3.3):
   (a) Einstein eq. violation; (b) (2+1)D dimensional mismatch;
   (c) lowered-index asymmetry (and isolated accidental symmetry point);
   (d) radial covariant divergence (plus formal alpha=-4 check);
   (e) ingoing Eddington-Finkelstein null geodesic T(k,k) and Kruskal
       Cauchy-horizon expansion at the Pythagorean benchmark.
4. Horizon quartic Eq. (3.6), temperature monotonicity Eq. (3.4)-(3.5),
   negative-mass boundaries, Eq. (3.7) small-alpha check, extremal/
   over-extremal witnesses, SI units conversion, and Rattle u32 bound.

Single-threaded execution; no external files or local paths required.
"""

from fractions import Fraction as F
import math
import sympy as sp


def verify_einstein_and_diagnostics():
    print("== 1. Full Symbolic 3D Einstein Tensor for qc-BTZ (Eqs. 3.1-3.3) ==")
    t, r_pos, phi = sp.symbols("t r phi", positive=True)
    l3, M, J, alpha = sp.symbols("l3 M J alpha", real=True)
    coords = [t, r_pos, phi]

    f = r_pos**2 / l3**2 - M + J**2 / (4 * r_pos**2) - alpha / r_pos
    g = sp.Matrix(
        [
            [-f + J**2 / (4 * r_pos**2), 0, -J / 2],
            [0, 1 / f, 0],
            [-J / 2, 0, r_pos**2],
        ]
    )
    det_g = sp.simplify(g.det())
    assert sp.simplify(det_g + r_pos**2) == 0
    ginv = sp.simplify(g.inv())
    print(f"  det(g) = {det_g}")

    n = 3
    Gamma = [[[sp.S.Zero] * n for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                s = sp.S.Zero
                for d in range(n):
                    s += ginv[a, d] * (
                        sp.diff(g[d, b], coords[c])
                        + sp.diff(g[d, c], coords[b])
                        - sp.diff(g[b, c], coords[d])
                    )
                Gamma[a][b][c] = sp.simplify(s / 2)

    Ric = sp.zeros(n, n)
    for b in range(n):
        for d in range(n):
            s = sp.S.Zero
            for a in range(n):
                s += sp.diff(Gamma[a][b][d], coords[a]) - sp.diff(
                    Gamma[a][b][a], coords[d]
                )
                for e in range(n):
                    s += (
                        Gamma[a][a][e] * Gamma[e][b][d]
                        - Gamma[a][d][e] * Gamma[e][b][a]
                    )
            Ric[b, d] = sp.simplify(s)

    R_scalar = sp.simplify(
        sum(ginv[a, b] * Ric[a, b] for a in range(n) for b in range(n))
    )
    assert sp.simplify(R_scalar + 6 / l3**2) == 0
    Ric_up = sp.simplify(ginv * Ric * ginv)
    K = sp.simplify(
        4 * sum(Ric[a, b] * Ric_up[a, b] for a in range(n) for b in range(n))
        - R_scalar**2
    )
    assert sp.simplify(K - (12 / l3**4 + 6 * alpha**2 / r_pos**6)) == 0
    print(f"  R = {R_scalar}, K = {K}")

    # G_3 = 1/8 => 8*pi*G_3 = pi
    E_down = sp.Matrix(
        [
            [
                sp.simplify(Ric[a, b] - (R_scalar / 2 + 1 / l3**2) * g[a, b])
                for b in range(n)
            ]
            for a in range(n)
        ]
    )
    T_true_mix = sp.Matrix(
        [
            [
                sp.simplify(sum(ginv[a, c] * E_down[c, b] for c in range(n)) / sp.pi)
                for b in range(n)
            ]
            for a in range(n)
        ]
    )

    diag_val = alpha / (2 * sp.pi * r_pos**3)
    off_val = 3 * J * alpha / (4 * sp.pi * r_pos**5)
    T_exp_true = sp.Matrix(
        [[diag_val, 0, 0], [0, diag_val, 0], [off_val, 0, -2 * diag_val]]
    )
    T_lit_mix = sp.Matrix(
        [[diag_val, 0, off_val], [0, diag_val, 0], [0, 0, -2 * diag_val]]
    )
    assert sp.simplify(T_true_mix - T_exp_true) == sp.zeros(3, 3)
    print(
        "  Exact <T^mu_nu>: diag(1,1,-2)*alpha/(2*pi*r^3) + "
        "(3*J*alpha/(4*pi*r^5))*delta^mu_phi*delta^t_nu"
    )
    print(
        "  Printed Eq. (3.3) swaps off-diagonal indices to delta^mu_t*delta^phi_nu."
    )

    T_true_down = sp.simplify(g * T_true_mix)
    T_lit_down = sp.simplify(g * T_lit_mix)
    assert sp.simplify(T_true_down - T_true_down.T) == sp.zeros(3, 3)
    asym_lit = sp.factor(T_lit_down[0, 2] - T_lit_down[2, 0])
    asym_exp = (
        3
        * J
        * alpha
        * (r_pos**3 * (l3**2 - 1) + M * l3**2 * r_pos + alpha * l3**2)
        / (4 * sp.pi * l3**2 * r_pos**6)
    )
    assert sp.simplify(asym_lit - asym_exp) == 0
    print(f"  T_true_{{t phi}} = {sp.simplify(T_true_down[0, 2])}")
    print(f"  T_lit_{{t phi}} - T_lit_{{phi t}} = {asym_lit}")

    def cov_div(Tmix):
        out = []
        for nu in range(n):
            s = sp.S.Zero
            for mu in range(n):
                s += sp.diff(Tmix[mu, nu], coords[mu])
                for lam in range(n):
                    s += (
                        Gamma[mu][mu][lam] * Tmix[lam, nu]
                        - Gamma[lam][mu][nu] * Tmix[mu, lam]
                    )
            out.append(sp.factor(s))
        return out

    div_true = cov_div(T_true_mix)
    div_lit = cov_div(T_lit_mix)
    assert div_true == [0, 0, 0]
    div_lit_exp = (
        -3
        * J**2
        * alpha
        * (alpha * l3**2 + 2 * l3**2 * r_pos**3 + 2 * r_pos**3)
        / (
            4
            * sp.pi
            * r_pos**7
            * (
                4 * r_pos**4
                - 4 * M * l3**2 * r_pos**2
                - 4 * alpha * l3**2 * r_pos
                + J**2 * l3**2
            )
        )
    )
    assert sp.simplify(div_lit[1] - div_lit_exp) == 0
    print(f"  nabla_mu T_true^mu_nu = {div_true}")
    print(f"  nabla_mu T_lit^mu_r   = {div_lit[1]}")

    k = sp.Matrix([1 / f, -1, J / (2 * r_pos**2 * f)])
    assert sp.simplify((k.T * g * k)[0]) == 0
    T_true_kk = sp.simplify((k.T * T_true_down * k)[0])
    T_lit_kk = sp.simplify((k.T * T_lit_down * k)[0])
    assert T_true_kk == 0
    assert sp.simplify(T_lit_kk - (-3 * J**2 * alpha / (8 * sp.pi * r_pos**7 * f))) == 0
    print(f"  EF null geodesic: T_true(k,k) = {T_true_kk}, T_lit(k,k) = {T_lit_kk}")

    print("\n== 2. Witness, Accidental Symmetry, Static Control & Kruskal Checks ==")
    subs_w1 = {l3: 2, M: 5, J: 4, alpha: 2, r_pos: 2}
    print(
        f"  Witness (l3=2,M=5,J=4,alpha=2,r=2): f={f.subs(subs_w1)}, "
        f"pi*T_true^phi_t={sp.simplify(sp.pi*T_true_mix[2,0].subs(subs_w1))}, "
        f"pi*T_true^t_phi={sp.simplify(sp.pi*T_true_mix[0,2].subs(subs_w1))}, "
        f"pi*asym={sp.simplify(sp.pi*asym_lit.subs(subs_w1))}, "
        f"pi*div_r={sp.simplify(sp.pi*div_lit[1].subs(subs_w1))}, "
        f"pi*T_lit(k,k)={sp.simplify(sp.pi*T_lit_kk.subs(subs_w1))}"
    )

    subs_w1_ext = {l3: 2, M: 5, J: 4, alpha: 2, r_pos: 5}
    print(
        f"  Exterior (l3=2,M=5,J=4,alpha=2,r=5): f={f.subs(subs_w1_ext)}, "
        f"pi*T_true^phi_t={sp.simplify(sp.pi*T_true_mix[2,0].subs(subs_w1_ext))}, "
        f"pi*T_true^t_phi={sp.simplify(sp.pi*T_true_mix[0,2].subs(subs_w1_ext))}"
    )

    subs_acc = {l3: sp.Rational(1, 2), M: 2, J: sp.Rational(1, 2), alpha: 1, r_pos: 1}
    print(
        f"  Accidental symmetry (l3=1/2,M=2,J=1/2,alpha=1,r=1): "
        f"f={f.subs(subs_acc)}, pi*asym={sp.simplify(sp.pi*asym_lit.subs(subs_acc))}, "
        f"pi*div_r={sp.simplify(sp.pi*div_lit[1].subs(subs_acc))}, "
        f"pi*T_lit(k,k)={sp.simplify(sp.pi*T_lit_kk.subs(subs_acc))}"
    )

    subs_static = {l3: 2, M: 5, J: 0, alpha: 2, r_pos: 2}
    assert sp.simplify(T_true_mix[2, 0].subs(subs_static)) == 0
    assert sp.simplify(asym_lit.subs(subs_static)) == 0
    assert sp.simplify(div_lit[1].subs(subs_static)) == 0
    assert sp.simplify(T_lit_kk.subs(subs_static)) == 0
    print("  Static control (J=0): all residuals identically 0.")

    subs_neg = {l3: 1, M: 1, J: 1, alpha: -4, r_pos: 1}
    print(
        f"  Formal alpha=-4 check (l3=M=J=r=1): "
        f"f={f.subs(subs_neg)}, pi*div_r={sp.simplify(sp.pi*div_lit[1].subs(subs_neg))}"
    )

    subs_pyth = {l3: 1, M: 85, J: 84, alpha: 1680}
    f_p = f.subs(subs_pyth)
    assert f_p.subs(r_pos, 1) == 0 and f_p.subs(r_pos, 14) == 0
    Om_m = (J / (2 * r_pos**2)).subs({**subs_pyth, r_pos: 1})
    eps = sp.symbols("eps")
    for label, Tmat in [("true", T_true_down), ("lit", T_lit_down)]:
        Tm = Tmat.subs(subs_pyth)
        Tvv = sp.simplify(
            (
                Tm[0, 0]
                + Om_m * (Tm[0, 2] + Tm[2, 0])
                + Om_m**2 * Tm[2, 2]
                + f_p * (alpha / (2 * sp.pi * r_pos**3)).subs(subs_pyth)
            )
            / 4
        )
        Tvphi = sp.simplify((Tm[0, 2] + Om_m * Tm[2, 2]) / 2)
        Tphiv = sp.simplify((Tm[2, 0] + Om_m * Tm[2, 2]) / 2)
        s_Tvv = sp.series(sp.pi * Tvv.subs(r_pos, 1 + eps), eps, 0, 3)
        print(
            f"  Kruskal r_-=1 ({label:4s}): pi*Tvv(1+eps)={s_Tvv}, "
            f"pi*T_vphi(1)={sp.simplify(sp.pi*Tvphi.subs(r_pos,1))}, "
            f"pi*T_phiv(1)={sp.simplify(sp.pi*Tphiv.subs(r_pos,1))}"
        )


def verify_horizons_units_rattle():
    print("\n== 3. Horizon Quartic, Monotonicity, Extremality & SI Units ==")
    l3, M, J, alpha, r_pos, rh, x = sp.symbols("l3 M J alpha r rh x", real=True)
    f = r_pos**2 / l3**2 - M + J**2 / (4 * r_pos**2) - alpha / r_pos
    alpha_of_rh = rh**3 / l3**2 - M * rh + J**2 / (4 * rh)
    fp_rh = sp.simplify(sp.diff(f, r_pos).subs({r_pos: rh, alpha: alpha_of_rh}))
    two_pi_Tp = sp.simplify(fp_rh / 2)
    dalpha_drh = sp.simplify(sp.diff(alpha_of_rh, rh))
    assert sp.simplify(dalpha_drh - rh * fp_rh) == 0
    d2piTp_dalpha = sp.factor(sp.diff(two_pi_Tp, rh) / dalpha_drh)
    N_x = 12 * x**2 + 4 * M * l3**2 * x + 3 * J**2 * l3**2
    disc = sp.factor(sp.discriminant(N_x, x))
    print(f"  d(2pi*T_+)/dalpha = {d2piTp_dalpha}")
    print(f"  Discriminant of N(x) = {disc}")
    for nm, vals in [
        ("Pyth outer r_+=14", {l3: 1, M: 85, J: 84, rh: 14}),
        ("Pyth inner r_-=1 (for T_+, negate for T_-)", {l3: 1, M: 85, J: 84, rh: 1}),
        ("Neg-M rot M=-1,J=1", {l3: 1, M: -1, J: 1, rh: sp.Rational(1, 2)}),
    ]:
        print(f"  {nm}: d(2pi*T_+)/dalpha = {sp.simplify(d2piTp_dalpha.subs(vals))}")

    assert 1**4 - 12 * 1**2 - 25 * 1 + 36 == 0 and 4**4 - 12 * 4**2 - 25 * 4 + 36 == 0
    assert 1**4 - 5 * 1**2 - 60 * 1 + 64 == 0 and 4**4 - 5 * 4**2 - 60 * 4 + 64 == 0
    for rc in (F(0), F(1, 2), F(1), F(2), F(3)):
        assert rc**4 - 5 * rc**2 - rc + 64 == (rc**2 - 3) ** 2 + (rc - F(1, 2)) ** 2 + F(219, 4) >= F(219, 4)

    def solve_newton(l3v, Mv, Jv, av, r0):
        rv = r0
        for _ in range(30):
            P = rv**4 / l3v**2 - Mv * rv**2 - av * rv + Jv**2 / 4
            Pp = 4 * rv**3 / l3v**2 - 2 * Mv * rv - av
            rv -= P / Pp
        return rv

    rp_sm, rm_sm = solve_newton(1.0, 85.0, 84.0, 0.01, 7.0), solve_newton(1.0, 85.0, 84.0, 0.01, 6.0)
    assert abs(rp_sm - (7.0 + 0.01 / 26.0)) < 2e-7 and abs(rm_sm - (6.0 - 0.01 / 26.0)) < 2e-7
    rp_ex, rm_ex = solve_newton(1.0, 2.0, 2.0, 1e-4, 1.01), solve_newton(1.0, 2.0, 2.0, 1e-4, 0.99)
    print(f"  Small-alpha (alpha=0.01): r_+={rp_sm:.10f}, r_-={rm_sm:.10f} (vs Eq.3.7 7+0.01/26, 6-0.01/26)")
    print(f"  Extremal (M=J=2,alpha=1e-4): r_pm={rm_ex:.8f}, {rp_ex:.8f} (O(sqrt(alpha))=+/-0.005)")

    a_ads1, T_ads1 = F(1, 4) ** 3 + F(1, 4), (3 * F(1, 4) + F(4)) / 2
    a_ads2, T_ads2 = F(1, 2) ** 3 + F(1, 2), (3 * F(1, 2) + F(2)) / 2
    a_cd1, T_cd1 = F(1, 4) ** 3 + F(1, 2) * F(1, 4), (3 * F(1, 4) + F(1, 2) * F(4)) / 2
    a_cd2, T_cd2 = F(3, 8) ** 3 + F(1, 2) * F(3, 8), (3 * F(3, 8) + F(1, 2) * F(8, 3)) / 2
    assert a_ads1 < a_ads2 and T_ads1 > T_ads2 and a_cd1 < a_cd2 and T_cd1 > T_cd2
    print(f"  Global AdS3 (M=-1,J=0): alpha {a_ads1}->{a_ads2}, 2pi*T_+ {T_ads1}->{T_ads2}")
    print(f"  Conical defect (M=-1/2,J=0): alpha {a_cd1}->{a_cd2}, 2pi*T_+ {T_cd1}->{T_cd2}")

    # (2+1)D dimensional check: [M, L, T]
    sub = lambda a, b: tuple(u - v for u, v in zip(a, b))
    add = lambda a, b: tuple(u + v for u, v in zip(a, b))
    DM, DL, DT = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    Dc = sub(DL, DT)
    DG3 = sub((2 * Dc[0], 2 * Dc[1], 2 * Dc[2]), DM)
    DrhoE = sub(DM, (0, 0, 2))
    assert add(sub(DG3, (4 * Dc[0], 4 * Dc[1], 4 * Dc[2])), DrhoE) == (0, -2, 0)
    assert sub(add(DT, DrhoE), sub(DrhoE, DT)) == (0, 0, 2)
    hbar_SI, c_SI, kB_SI = 1.054571817e-34, 299792458.0, 1.380649e-23
    T_plus_SI = (hbar_SI * c_SI / kB_SI) * (247 / 14) / (2 * math.pi * 1000.0)
    Om_plus_SI = c_SI * (3 / 14) / 1000.0
    print(f"  SI (l3=1 km): T_+={T_plus_SI:.6e} K, Omega_+={Om_plus_SI:.3f} rad/s; [T^t_phi]/[T^phi_t]=T^2 (geom L^2)")

    # Rattle u32 body bound check (static arithmetic only; Rattle compiler not run)
    assert 65534 * 65535 == 4294770690 < 2**32
    assert 217 * (217 + 85) == 65534 and 65534 * (65534 + 1) == 4294770690
    assert 254 * 255 * (254 * 255 + 65535) == 8439854850 > 2**32 - 1
    assert 255**4 + 254 * 255 * (254 * 255 + 765) == 8472952575 > 2**32 - 1
    print(
        "  Rattle u32 arithmetic check: (217,85,1) attains max J4=4294770690 < 2^32; "
        "dropping c0<=65535 overflows at (254,1,65535) -> 8439854850."
    )


if __name__ == "__main__":
    verify_einstein_and_diagnostics()
    verify_horizons_units_rattle()
