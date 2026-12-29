"""Independent verification of Tian & Meng (2024) Axioms 13(10), 663
(DOI: 10.3390/axioms13100663) for OpenSciLang pool/legacy-4bfd0eb9eb6c.

Pure standard library, single-threaded, exact analytic derivatives & Fraction algebra.
No author-supplied code is executed or imported.
"""

from fractions import Fraction as F
import cmath
import math


def ups_derived(a, c, k, r, w):
    return (2 * a * a * k * r - c * k * w - 8 * a * c * k * r * r + 8 * c * c * k * r ** 3) / (a - 3 * c * r)


def ups_paper(a, c, k, r, w):
    return (2 * a * a * k * r - c * k * w - 8 * a * c * k * r * r + 8 * c * k * r ** 3) / (a - 3 * c * r)


def omega_formula(a, c, k, r, p2):
    return a * r * r - c * r ** 3 - a * k * k * p2 + 3 * c * k * k * r * p2


def m1_principal(a, b, c, d, k, r, p4):
    return 1j * math.sqrt(2.0) * k * cmath.sqrt(a - 3 * c * r) * cmath.sqrt(p4) / cmath.sqrt(b - d * r)


def eval_u_and_XT_derivs(kind, P, m1, X, T, xi0=0.0):
    """Exact analytic derivatives of u = m1 * phi(xi) * exp(i*(r*X - w*T))
    with respect to conformable coordinates X = x^beta/beta, T = t^alpha/alpha.
    Note: D_x^beta = d/dX and D_t^alpha = d/dT on x,t > 0 by Lemma 1(6).
    """
    k, r, w, v, p2, p4 = P["k"], P["r"], P["w"], P["v"], P["p2"], P["p4"]
    s = math.sqrt(p2)
    xi = k * X - v * T - xi0
    z = s * xi
    if kind == "sech":
        amp = math.sqrt(-p2 / p4)
        se = 1.0 / math.cosh(z)
        th = math.tanh(z)
        f = amp * se
        f1 = -amp * s * se * th
        # f'' = p2 f + 2 p4 f^3
        f2 = p2 * f + 2.0 * p4 * f ** 3
        # f''' = p2 f' + 6 p4 f^2 f'
        f3 = (p2 + 6.0 * p4 * f * f) * f1
    elif kind == "csch":
        amp = math.sqrt(p2 / p4)
        cs = 1.0 / math.sinh(z)
        ct = math.cosh(z) / math.sinh(z)
        f = amp * cs
        f1 = -amp * s * cs * ct
        # f'' = p2 f + 2 p4 f^3? Wait: check directly!
        # (csch z)' = -csch z coth z
        # (csch z)'' = csch z (coth^2 z + csch^2 z) = csch z (1 + 2 csch^2 z) = cs + 2 cs^3
        # With f = sqrt(p2/p4) cs: f'' = p2 f + 2 p4 f^3!
        f2 = p2 * f + 2.0 * p4 * f ** 3
        f3 = (p2 + 6.0 * p4 * f * f) * f1
    else:
        raise ValueError(kind)

    ph = cmath.exp(1j * (r * X - w * T))
    g = f
    gT = -v * f1
    gX = k * f1
    gXX = k * k * f2
    gXXX = k ** 3 * f3

    u = m1 * ph * g
    uT = m1 * ph * (gT - 1j * w * g)
    uX = m1 * ph * (gX + 1j * r * g)
    uXX = m1 * ph * (gXX + 2j * r * gX - r * r * g)
    uXXX = m1 * ph * (gXXX + 3j * r * gXX - 3.0 * r * r * gX - 1j * r ** 3 * g)
    return u, uT, uX, uXX, uXXX, g, gX, gXX, gXXX


def pde_residual_exact(kind, P, m1, X, T, xi0=0.0):
    u, uT, uX, uXX, uXXX, *_ = eval_u_and_XT_derivs(kind, P, m1, X, T, xi0)
    a, b, c, d = P["a"], P["b"], P["c"], P["d"]
    abs2 = abs(u) ** 2
    return 1j * uT + a * uXX + b * abs2 * u + 1j * (c * uXXX + d * abs2 * uX)


def simpson(fn, lo, hi, n=2400):
    assert n % 2 == 0
    h = (hi - lo) / n
    tot = fn(lo) + fn(hi)
    for i in range(1, n):
        tot += (4.0 if i % 2 else 2.0) * fn(lo + i * h)
    return tot * h / 3.0


def main():
    print("== 1. Exact Fraction check of Eqs. (9)-(13) ==", flush=True)
    for label, (a, b, c, k, r, p2, p4) in [
        ("c=2 (author params)", (F(1), F(1), F(2), F(1), F(1), F(1), F(-1))),
        ("c=3 (independent)", (F(2), F(1), F(3), F(1), F(1), F(1), F(-2))),
    ]:
        d = 3 * b * c / a
        w = omega_formula(a, c, k, r, p2)
        n2 = -2 * k * k * (a - 3 * c * r) * p4 / (b - d * r)
        vd = ups_derived(a, c, k, r, w)
        vp = ups_paper(a, c, k, r, w)
        assert vd - vp == 8 * c * (c - 1) * k * r ** 3 / (a - 3 * c * r)
        print(f"{label}: d={d}, w={w}, n^2={n2}, v_derived={vd}, v_paper={vp}, diff={vd-vp}", flush=True)
        for nm, v in (("derived", vd), ("paper", vp)):
            c11_1 = -v + 2 * a * k * r - 3 * c * k * r * r + c * k ** 3 * p2
            c11_3 = d * k / 3 + 2 * c * k ** 3 * p4 / n2
            c9_1 = w - a * r * r + c * r ** 3 + k * k * (a - 3 * c * r) * p2
            c9_3 = (b - d * r) + 2 * k * k * (a - 3 * c * r) * p4 / n2
            print(f"  [{nm:7s}] Eq.(9): ({c9_1}, {c9_3}) | Eq.(11): ({c11_1}, {c11_3})", flush=True)

    print("\n== 2. Paper Figs. 1-6 parameter consistency ==", flush=True)
    figs = [
        ("Fig1", dict(a=1, b=1, c=1, k=1, r=1, v=1, d=3, w=4, p2=2, p4=-3)),
        ("Fig2", dict(a=1, b=1, c=1, k=1, r=1, v=1, d=3, w=4, p2=2, p4=1)),
        ("Fig3", dict(a=1, b=1, c=1, k=math.sqrt(2), r=1, v=math.sqrt(2), d=3, w=4, p2=1, p4=1)),
        ("Fig4", dict(a=1, b=1, c=1, k=1, r=1, v=1, d=3, w=4, p2=2, p4=-1)),
        ("Fig5/6", dict(a=1, b=2, c=1, k=1, r=1, v=-2, d=6, w=-2, p2=-1, p4=1)),
    ]
    for nm, P in figs:
        d_ok = 3 * P["b"] * P["c"] / P["a"]
        w_ok = omega_formula(P["a"], P["c"], P["k"], P["r"], P["p2"])
        v_ok = ups_derived(P["a"], P["c"], P["k"], P["r"], P["w"])
        m1 = m1_principal(P["a"], P["b"], P["c"], P["d"], P["k"], P["r"], P["p4"])
        n2 = -2 * P["k"] ** 2 * (P["a"] - 3 * P["c"] * P["r"]) * P["p4"] / (P["b"] - P["d"] * P["r"])
        print(f"  {nm:6s}: d={d_ok:.4g} (paper {P['d']}), w={w_ok:.4g} (paper {P['w']}), v={v_ok:.6g} (paper {P['v']:.6g}), m1={m1.real:+.4f}{m1.imag:+.4f}j, n^2={n2:+.4f}", flush=True)

    print("\n== 3. Exact analytic PDE residual checks ==", flush=True)
    pts_xt_int = [(0.0, 0.0), (0.7, 0.3), (1.3, 0.5), (2.1, 0.2), (-0.8, 1.1)]
    pts_xt_frac = [(0.7, 0.3), (1.3, 0.9), (2.1, 1.7), (0.9, 2.4), (1.8, 0.4)]

    def to_XT(x, t, al, be):
        return x ** be / be, t ** al / al

    # Fig 1 u1
    P1 = figs[0][1]
    m1_1 = m1_principal(P1["a"], P1["b"], P1["c"], P1["d"], P1["k"], P1["r"], P1["p4"])
    for lbl, al, be, pts in [("alpha=beta=1", 1.0, 1.0, pts_xt_int), ("alpha=1/2,beta=1/3", 0.5, 1/3, pts_xt_frac)]:
        rs = [abs(pde_residual_exact("sech", P1, m1_1, *to_XT(x, t, al, be))) for x, t in pts]
        print(f"  Fig1 u1 ({lbl}): max|R| = {max(rs):.3e}", flush=True)

    # Fig 2 u2 (csch)
    P2 = figs[1][1]
    m1_2 = m1_principal(P2["a"], P2["b"], P2["c"], P2["d"], P2["k"], P2["r"], P2["p4"])
    for lbl, al, be, pts in [("alpha=beta=1", 1.0, 1.0, pts_xt_int[1:]), ("alpha=1/2,beta=1/3", 0.5, 1/3, pts_xt_frac)]:
        rs = [abs(pde_residual_exact("csch", P2, m1_2, *to_XT(x, t, al, be))) for x, t in pts]
        print(f"  Fig2 u2 ({lbl}): min|R|={min(rs):.3e}, max|R|={max(rs):.3e}", flush=True)

    # Exact decomposition at xi = 0.4 for Fig 2 (remove constant phase i)
    xi04 = 0.4
    s2 = math.sqrt(2.0)
    chi = 2.0 / math.sinh(s2 * xi04)
    chi1 = -2.0 * s2 * math.cosh(s2 * xi04) / (math.sinh(s2 * xi04) ** 2)
    chi2 = 2.0 * chi + chi ** 3
    chi3 = 2.0 * chi1 + 3.0 * chi ** 2 * chi1
    res_re = -4.0 * chi ** 3
    res_im = 6.0 * chi ** 2 * chi1
    r_direct = abs(pde_residual_exact("csch", P2, m1_2, 0.4, 0.0))
    print(f"  Fig2 xi=0.4: chi={chi:.8f}, chi'={chi1:.8f}, Re-part={res_re:.5f}, Im-part={res_im:.5f}, |hypot|={math.hypot(res_re, res_im):.5f}, |PDE exact|={r_direct:.5f}", flush=True)

    # c=2 PDE residual: derived v=-2 vs paper v=6/5
    P_c2_base = dict(a=1, b=1, c=2, k=1, r=1, d=6, w=4, p2=1, p4=-1)
    m1_c2 = m1_principal(1, 1, 2, 6, 1, 1, -1)
    for lbl, v in [("derived v=-2", -2.0), ("paper Eq.(13) v=6/5", 6/5)]:
        P_t = dict(P_c2_base, v=v)
        rs = [abs(pde_residual_exact("sech", P_t, m1_c2, x, t)) for x, t in pts_xt_int]
        print(f"  c=2 ({lbl}): max|R| = {max(rs):.3e}", flush=True)

    print("\n== 4. Norm budget and local flux identity for Fig1 u1 ==", flush=True)
    # Local conservation law: d_t |u|^2 + d_x J = 0, J = 2a Im(conj(u) u_x) + c(2 Re(conj(u) u_xx) - |u_x|^2) + (d/2)|u|^4
    def flux_check(X, T, h=1e-5):
        def rho_fn(x_, t_):
            return abs(eval_u_and_XT_derivs("sech", P1, m1_1, x_, t_)[0]) ** 2

        def J_fn(x_, t_):
            u, _, uX, uXX, *_ = eval_u_and_XT_derivs("sech", P1, m1_1, x_, t_)
            a, c, d = P1["a"], P1["c"], P1["d"]
            return 2 * a * (u.conjugate() * uX).imag + c * (2 * (u.conjugate() * uXX).real - abs(uX) ** 2) + 0.5 * d * abs(u) ** 4

        rho_t = (rho_fn(X, T + h) - rho_fn(X, T - h)) / (2 * h)
        J_x = (J_fn(X + h, T) - J_fn(X - h, T)) / (2 * h)
        return rho_t + J_x

    print(f"  local d_t|u|^2 + d_x J at (X,T)=(0.7,0.3): {flux_check(0.7, 0.3):+.3e}", flush=True)
    N_full = simpson(lambda X: 4.0 / (math.cosh(s2 * (X - 0.5)) ** 2), -30.0, 30.0, n=2400)
    print(f"  full-line N(T=0.5) = {N_full:.12f} vs exact 4*sqrt(2) = {4*math.sqrt(2):.12f}", flush=True)
    for T in (0.0, 0.5, 1.0, 3.0, 10.0):
        nq = simpson(lambda X: 4.0 / (math.cosh(s2 * (X - T)) ** 2), 0.0, 40.0, n=2400)
        nc = (4.0 / s2) * (1.0 + math.tanh(s2 * T))
        print(f"  half-line T={T:4.1f}: quad={nq:.12f}  closed={nc:.12f}  diff={abs(nq-nc):.2e}", flush=True)


if __name__ == "__main__":
    main()
