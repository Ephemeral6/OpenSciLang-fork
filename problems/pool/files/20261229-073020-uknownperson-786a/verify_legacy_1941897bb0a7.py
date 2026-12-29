#!/usr/bin/env python3
"""Independent verification script for OpenSciLang record legacy-1941897bb0a7
(audit of Tian & Meng, 2024, Axioms, 13(10), 663, doi:10.3390/axioms13100663).

Uses Python standard library only (fractions.Fraction, cmath, math).
Never executes author scripts.
"""

import cmath
from fractions import Fraction as Q
import math


def eval_pde_analytic(a, b, c, d, k, r, w, v, m1, fn, X, T):
    xi = k * X - v * T
    th = r * X - w * T
    p0, p1, p2, p3 = fn(xi)
    E = cmath.exp(1j * th)
    u = m1 * p0 * E
    u_T = m1 * (-v * p1 - 1j * w * p0) * E
    u_X = m1 * (k * p1 + 1j * r * p0) * E
    u_XX = m1 * (k * k * p2 + 2j * k * r * p1 - r * r * p0) * E
    u_XXX = m1 * (k ** 3 * p3 + 3j * k * k * r * p2 - 3 * k * r * r * p1 - 1j * r ** 3 * p0) * E
    u2 = abs(u) ** 2
    R = 1j * u_T + a * u_XX + b * u2 * u + 1j * (c * u_XXX + d * u2 * u_X)
    R_master = m1 * (abs(m1) ** 2 - m1 ** 2) * ((b - d * r) * p0 ** 3 + 1j * d * k * p0 ** 2 * p1) * E
    return abs(R), abs(R - R_master)


def sech_d(s, amp):
    def f(xi):
        se = 1.0 / math.cosh(s * xi)
        th = math.tanh(s * xi)
        p0 = amp * se
        p1 = -s * p0 * th
        return p0, p1, s ** 2 * p0 * (1 - 2 * se ** 2), s ** 2 * p1 * (1 - 6 * se ** 2)
    return f


def csch_d(s, amp):
    def f(xi):
        cs = 1.0 / math.sinh(s * xi)
        ct = 1.0 / math.tanh(s * xi)
        p0 = amp * cs
        p1 = -s * p0 * ct
        return p0, p1, s ** 2 * p0 * (1 + 2 * cs ** 2), s ** 2 * p1 * (1 + 6 * cs ** 2)
    return f


def exp3_d(xi):
    e1 = math.exp(xi)
    e2 = e1 * e1
    D = e2 - 4.0
    return (
        4.0 * e1 / D,
        -4.0 * e1 * (e2 + 4.0) / D ** 2,
        4.0 * e1 * (e2 ** 2 + 24.0 * e2 + 16.0) / D ** 3,
        -4.0 * e1 * (e2 ** 3 + 92.0 * e2 ** 2 + 368.0 * e2 + 64.0) / D ** 4,
    )


def sec_d(shift):
    def f(xi):
        sc = 1.0 / math.cos(xi - shift)
        tn = math.tan(xi - shift)
        p1 = sc * tn
        return sc, p1, sc * (2 * sc ** 2 - 1), p1 * (6 * sc ** 2 - 1)
    return f


def main():
    print("== 1. Eq.(12)->(13) c=2 witness & cancellation m1^2 = -2 k^2 a p4 / b ==")
    a, b, c, k, r, p2, p4 = Q(1), Q(1), Q(2), Q(1), Q(1), Q(1), Q(-1)
    d = 3 * b * c / a
    w = a * r ** 2 - c * r ** 3 - k ** 2 * (a - 3 * c * r) * p2
    v_der = (2 * a ** 2 * k * r - c * k * w - 8 * a * c * k * r ** 2 + 8 * c ** 2 * k * r ** 3) / (a - 3 * c * r)
    v_prt = (2 * a ** 2 * k * r - c * k * w - 8 * a * c * k * r ** 2 + 8 * c * k * r ** 3) / (a - 3 * c * r)
    lin_der = -v_der + 2 * a * k * r - 3 * c * k * r ** 2 + c * k ** 3 * p2
    lin_prt = -v_prt + 2 * a * k * r - 3 * c * k * r ** 2 + c * k ** 3 * p2
    print(f"c=2: d={d}, w={w}, v_der={v_der}, v_prt={v_prt}, eq11_lin(der)={lin_der}, eq11_lin(prt)={lin_prt}")
    print(f"cancellation check: -2*k^2*(a-3cr)*p4/(b-dr) == -2*k^2*a*p4/b -> {-2*k**2*(a-3*c*r)*p4/(b-d*r) == -2*k**2*a*p4/b}")

    print("\n== 2. Exact rational (Fraction) PDE residuals for u1..u6 & controls ==")
    cases = [
        ("Fig 1 (u1, paper)",                 1,  1, 1,  3, 1, 1,  4,  1,  2, -3, Q(32, 75)),
        ("Fig 4 (u4, paper, == u1)",          1,  1, 1,  3, 1, 1,  4,  1,  2, -1, Q(32, 25)),
        ("Fig 2 (u2, paper)",                 1,  1, 1,  3, 1, 1,  4,  1,  2,  1, Q(32, 9)),
        ("Fig 2 CTRL (defocus b=-1,d=-3)",    1, -1, 1, -3, 1, 1,  4,  1,  2,  1, Q(32, 9)),
        ("Fig 3 (u3, paper)",                 1,  1, 1,  3, 2, 1,  4,  1,  1,  1, Q(144, 25)),
        ("Fig 3 CTRL (defocus b=-1,d=-3)",    1, -1, 1, -3, 2, 1,  4,  1,  1,  1, Q(144, 25)),
        ("Fig 3 CTRL (focus p4=-1)",          1,  1, 1,  3, 2, 1,  4,  1,  1, -1, Q(144, 169)),
        ("Fig 5 (u5, paper)",                 1,  2, 1,  6, 1, 1, -2, -2, -1,  1, Q(25, 16)),
        ("Fig 5 CTRL (defocus b=-2,d=-6)",    1, -2, 1, -6, 1, 1, -2, -2, -1,  1, Q(25, 16)),
        ("Fig 6 (u6, paper)",                 1,  2, 1,  6, 1, 1, -2, -2, -1,  1, Q(25, 16)),
        ("Fig 6 CTRL (defocus b=-2,d=-6)",    1, -2, 1, -6, 1, 1, -2, -2, -1,  1, Q(25, 16)),
    ]
    for name, a, b, c, d, k2, r, w, vk, p2, p4, phi2 in cases:
        a, b, c, d, k2, r, w, vk, p2, p4 = map(Q, (a, b, c, d, k2, r, w, vk, p2, p4))
        m1_sq = -2 * k2 * a * p4 / b
        m1_abs = abs(m1_sq)
        re_p = (w - a * r ** 2 + c * r ** 3) + (b - d * r) * m1_abs * phi2 + k2 * (a - 3 * c * r) * (p2 + 2 * p4 * phi2)
        im_p = (-vk + 2 * a * r - 3 * c * r ** 2) + d * m1_abs * phi2 + c * k2 * (p2 + 6 * p4 * phi2)
        print(f"  {name:34s}: m1^2={str(m1_sq):>3s} | Re/phi={str(re_p):>9s} | Im/(k*phi')={str(im_p):>9s}")

    # u1 == u4 exact check at e^(sqrt(2)*xi)=2
    s_sech = Q(4, 5)
    print(f"u1==u4 amplitude^2 check at e^(sqrt(2)*xi)=2: u1={6*Q(2,3)*s_sech**2}, u4={2*(2*s_sech**2)}")

    # Degenerate phi == 1 control
    a, b, c, d, k, r, w, v, p2, p4, m1_sq = Q(1), Q(1), Q(1), Q(3), Q(1), Q(1), Q(2), Q(0), Q(1), Q(-1), Q(2)
    r_const = (w - a * r ** 2 + c * r ** 3) + (b - d * r) * abs(m1_sq) * 1 + 0  # phi'=phi''=0
    print(f"Degenerate phi==1 control: satisfies (phi')^2=p2*phi^2+p4*phi^4 ({0 == p2 + p4}), R/u={r_const}")

    print("\n== 3. Direct analytical complex PDE residuals (no finite differences) ==")
    s2 = math.sqrt(2.0)
    pts = [("(X=0.7,T=0.3)", 0.7, 0.3), ("frac(x=1.5,t=0.8)", 3.0 * 1.5 ** (1.0 / 3.0), 2.0 * 0.8 ** 0.5)]
    an_cases = [
        ("Fig 1 (u1)",    1,  1, 1,  3, 1,  1,  4,  1, -math.sqrt(6), sech_d(s2, math.sqrt(2 / 3))),
        ("Fig 4 (u4)",    1,  1, 1,  3, 1,  1,  4,  1, -s2,           sech_d(s2, s2)),
        ("Fig 2 (u2)",    1,  1, 1,  3, 1,  1,  4,  1,  1j * s2,      csch_d(s2, s2)),
        ("Fig 2 defocus", 1, -1, 1, -3, 1,  1,  4,  1, -s2,           csch_d(s2, s2)),
        ("Fig 3 (u3)",    1,  1, 1,  3, s2, 1,  4, s2,  2j,           exp3_d),
        ("Fig 3 defocus", 1, -1, 1, -3, s2, 1,  4, s2, -2.0,          exp3_d),
        ("Fig 5 (u5)",    1,  2, 1,  6, 1,  1, -2, -2,  1j,           sec_d(0.0)),
        ("Fig 5 defocus", 1, -2, 1, -6, 1,  1, -2, -2, -1.0,          sec_d(0.0)),
        ("Fig 6 (u6)",    1,  2, 1,  6, 1,  1, -2, -2,  1j,           sec_d(math.pi / 4.0)),
        ("Fig 6 defocus", 1, -2, 1, -6, 1,  1, -2, -2, -1.0,          sec_d(math.pi / 4.0)),
    ]
    for name, a, b, c, d, k, r, w, v, m1, fn in an_cases:
        out = []
        for pl, X, T in pts:
            rr, rm = eval_pde_analytic(a, b, c, d, k, r, w, v, m1, fn, X, T)
            out.append(f"{pl}: |R|={rr:.6e} (master diff {rm:.2e})")
        print(f"  {name:14s}: " + " | ".join(out))

    print("\n== 4. Def.1(2), Lemma 1(5), Eq.(15) L5, Eq.(20) & interval counterexample ==")
    q_def1 = ((Q(1) - Q(1, 1000)) ** 2 - Q(1)) / Q(1, 1000)
    print(f"Def.1(2) f=t^2, a=1/2, t=1, eps=1e-3: {q_def1} (-> -2 vs Lemma 1(2) +2)")
    print(f"Lemma 1(5) f=1, g=t, a=1, t=1: printed={Q(1*0+1*1, 1)}, true={Q(1*0-1*1, 1)}")
    print(f"Eq.(15) L5 coeff (m_-1=2, m1=1): printed={3*(2**2)*2*(1**2)}, true={3*2*(1**2)}")

    c2, c3, sc4, fv, fp = Q(1), Q(7), Q(2), Q(1), Q(2)
    c4 = sc4 ** 2
    F = (4 * fv ** 2 - c2) / (c3 - 4 * sc4 * fv)
    Fp = (8 * fv * fp * (c3 - 4 * sc4 * fv) + 4 * sc4 * fp * (4 * fv ** 2 - c2)) / (c3 - 4 * sc4 * fv) ** 2
    lhs = Fp ** 2 - c2 * F ** 2 - c3 * F ** 3 - c4 * F ** 4
    H = (4 * sc4 * fv ** 2 - 2 * c3 * fv + c2 * sc4) ** 2
    num = 16 * (fp - fv ** 2 + c2 / 4) * (fp + fv ** 2 - c2 / 4) * H
    rhs_fix = num / (4 * sc4 * fv - c3) ** 4
    rhs_prt = num / (4 * Q(1) * fv - c3) ** 4
    print(f"Eq.(20) denom check: LHS={lhs}, RHS_fix={rhs_fix}, RHS_prt={rhs_prt} (ratio={lhs/rhs_prt})")
    # Single-point f' = -3/4
    fp_n = c2 / 4 - fv ** 2
    Fp_n = (8 * fv * fp_n * (c3 - 4 * sc4 * fv) + 4 * sc4 * fp_n * (4 * fv ** 2 - c2)) / (c3 - 4 * sc4 * fv) ** 2
    print(f"Eq.(20) single-point f'={fp_n}: F={F}, LHS={Fp_n**2 - c2*F**2 - c3*F**3 - c4*F**4}")
    # Positive-F interval counterexample: c2=1, c3=4, c4=0, q=3e^xi, f=(q+1)/(2(q-1))
    # Verify algebraically at 3 rational points q in {2, 3, 5}
    for qq in (Q(2), Q(3), Q(5)):
        f_v = (qq + 1) / (2 * (qq - 1))
        fp_v = -qq / ((qq - 1) ** 2)  # df/dxi = q * d/dq[(q+1)/(2(q-1))] = -q/(q-1)^2
        F_v = f_v ** 2 - Q(1, 4)
        Fp_v = 2 * f_v * fp_v
        ok_19 = (Fp_v ** 2 == F_v ** 2 + 4 * F_v ** 3)
        print(f"Interval CE q={qq}: F={F_v} (>0), f'={fp_v}, f^2-1/4={F_v}, f'==-F:{fp_v==-F_v}, eq19:{ok_19}")

    print("\n== 5. Half-line L2 norm check for u1==u4 ==")
    # N_full = integral_{-inf}^{inf} 4 sech^2(sqrt(2)*(X-T)) dX = 4*sqrt(2)
    # N_half(T=0.3) = integral_0^{inf} 4 sech^2(sqrt(2)*(X-0.3)) dX
    T0 = 0.3
    n_exact = 4.0 * math.sqrt(2.0)
    h_exact = (4.0 / math.sqrt(2.0)) * (1.0 + math.tanh(math.sqrt(2.0) * T0))
    # Composite Simpson check on [0, 30]
    n_s, L = 2000, 30.0
    h = L / n_s
    s = 0.0
    for i in range(n_s + 1):
        X = i * h
        val = 4.0 / (math.cosh(s2 * (X - T0)) ** 2)
        w = 1 if (i == 0 or i == n_s) else (4 if i % 2 == 1 else 2)
        s += w * val
    h_num = s * h / 3.0
    print(f"N_full={n_exact:.8f}; N_half(T=0.3) exact={h_exact:.8f}, Simpson={h_num:.8f}, diff={abs(h_exact-h_num):.2e}")
    print("DONE")


if __name__ == "__main__":
    main()
