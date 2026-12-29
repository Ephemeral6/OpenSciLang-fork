"""Independent verification of Kudaibergenov & Syzdykova (2025) k=1 sech soliton
(DOI: 10.1088/1742-6596/3027/1/012028) for OpenSciLang pool/legacy-05ad608040cf.

Pure standard library, single-threaded, bounded loops.
No author-supplied code is executed or imported.
"""

from fractions import Fraction
import cmath
import math


def sech(u: float) -> float:
    return 1.0 / math.cosh(u)


def tanh(u: float) -> float:
    return math.tanh(u)


def analytic_q_and_derivs(x: float, t: float, a: float, b: float, c: float, A: float, kappa: float):
    """Exact analytic derivatives of q(x,t) = A * exp(i(ax+bt)) * sech(kappa*(x+ct))."""
    xi = x + c * t
    u = kappa * xi
    ph = cmath.exp(1j * (a * x + b * t))
    s = sech(u)
    th = tanh(u)
    Q = A * s
    Q1 = -A * kappa * s * th
    # Q'' = kappa^2 Q - 2 kappa^2 Q^3 / A^2 = A kappa^2 s (1 - 2 s^2)
    Q2 = A * kappa * kappa * s * (1.0 - 2.0 * s * s)
    # Q''' = kappa^2 Q' - 6 kappa^2 Q^2 Q' / A^2 = Q1 * kappa^2 * (1 - 6 s^2)
    Q3 = Q1 * kappa * kappa * (1.0 - 6.0 * s * s)

    q = ph * Q
    qt = ph * (1j * b * Q + c * Q1)
    qx = ph * (1j * a * Q + Q1)
    qxx = ph * (-a * a * Q + 2j * a * Q1 + Q2)
    qxxx = ph * (-1j * a ** 3 * Q - 3.0 * a * a * Q1 + 3j * a * Q2 + Q3)
    abs2 = Q * Q
    abs2_x = 2.0 * Q * Q1
    q_abs2_x = qx * abs2 + q * abs2_x
    return q, qt, qx, qxx, qxxx, abs2, abs2_x, q_abs2_x


def residual_analytic(x, t, a, b, c, A, kappa, b1, b2, b3, nu, gamma, lam):
    q, qt, qx, qxx, qxxx, abs2, abs2_x, q_abs2_x = analytic_q_and_derivs(x, t, a, b, c, A, kappa)
    return (
        1j * qt
        + b1 * qxx
        + b2 * q * abs2
        - 1j * b3 * qx
        + 1j * nu * qxxx
        - 1j * gamma * q_abs2_x
        - 1j * lam * q * abs2_x
    )


def fd_weights_4th(order: int):
    """4th-order central finite-difference weights on uniform stencil."""
    if order == 1:
        return [(-2, 1/12), (-1, -2/3), (1, 2/3), (2, -1/12)]
    if order == 2:
        return [(-2, -1/12), (-1, 4/3), (0, -5/2), (1, 4/3), (2, -1/12)]
    if order == 3:
        return [(-3, 1/8), (-2, -1), (-1, 13/8), (1, -13/8), (2, 1), (3, -1/8)]
    raise ValueError(order)


def fd_eval(fn, x0, order, h):
    return sum(w * fn(x0 + k * h) for k, w in fd_weights_4th(order)) / (h ** order)


def residual_fd(x, t, a, b, c, A, kappa, b1, b2, b3, nu, gamma, lam, h=0.01):
    def q_fn(xx, tt):
        return A * cmath.exp(1j * (a * xx + b * tt)) * sech(kappa * (xx + c * tt))
    fx = lambda xx: q_fn(xx, t)
    ft = lambda tt: q_fn(x, tt)
    rho = lambda xx: abs(q_fn(xx, t)) ** 2
    q0 = q_fn(x, t)
    return (
        1j * fd_eval(ft, t, 1, h)
        + b1 * fd_eval(fx, x, 2, h)
        + b2 * q0 * rho(x)
        - 1j * b3 * fd_eval(fx, x, 1, h)
        + 1j * nu * fd_eval(fx, x, 3, h)
        - 1j * gamma * fd_eval(lambda xx: q_fn(xx, t) * rho(xx), x, 1, h)
        - 1j * lam * q0 * fd_eval(rho, x, 1, h)
    )


def exact_params(a, b1, b3, nu, gamma, lam, kappa=Fraction(1)):
    den = 3 * gamma + 2 * lam
    A2 = -6 * nu * kappa * kappa / den
    c = 3 * a * a * nu - 2 * a * b1 + b3 - nu * kappa * kappa
    b = a ** 3 * nu + b3 * a - b1 * a * a - (c + 2 * a * b1 - b3 - 3 * a * a * nu) * (b1 - 3 * a * nu) / nu
    b2_paper = -(b1 * (3 * gamma + 2 * lam) - 12 * a * nu * gamma - 6 * a * nu * lam) / (3 * nu)
    b2_corr = (-b1 * (3 * gamma + 2 * lam) + 6 * a * nu * gamma + 6 * a * nu * lam) / (3 * nu)
    return A2, c, b, b2_paper, b2_corr


def simpson(fn, lo=-30.0, hi=30.0, n=2400):
    assert n % 2 == 0
    h = (hi - lo) / n
    total = fn(lo) + fn(hi)
    for i in range(1, n):
        total += (4.0 if i % 2 else 2.0) * fn(lo + i * h)
    return total * h / 3.0


def main():
    test_pts = [(0.0, 0.0), (0.3, 0.0), (-1.1, 0.7), (2.0, -0.4), (0.0, 1.3)]

    print("== 1. Exact algebraic check for general power k (rational sample) ==", flush=True)
    for k in (1, 2, 3):
        a, b1, nu, gamma, lam = Fraction(2, 3), Fraction(5, 4), Fraction(1, 2), Fraction(-3, 5), Fraction(7, 10)
        b2_paper = -(b1 * (gamma + 2 * k * gamma + 2 * lam * k) - 4 * a * nu * gamma * (2 * k + 1) - 6 * a * nu * lam * k) / (2 * k * nu + nu)
        b2_corr = (-b1 * (gamma + 2 * k * gamma + 2 * lam * k) + 2 * a * nu * gamma * (2 * k + 1) + 6 * a * nu * lam * k) / (2 * k * nu + nu)
        diff = b2_paper - b2_corr
        assert diff == 2 * a * gamma, f"Mismatch at k={k}: {diff}"
        print(f"k={k}: b2_paper - b2_corr = {diff} == 2*a*gamma = {2*a*gamma}", flush=True)

    print("\n== 2. Residual checks (exact analytic + 4th-order central FD, h=0.01) ==", flush=True)
    cases = [
        ("P1 (a=1, g=-1, lam=-1/2, kappa=1, rederived b2)", Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1), "corr"),
        ("R2 (P1 params, paper Eq.(10) b2)", Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1), "paper"),
        ("P2 (P1, kappa=2, rederived b2)", Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2), Fraction(-1), Fraction(-1, 2), Fraction(2), "corr"),
        ("P3 (a=0, coincides)", Fraction(0), Fraction(1), Fraction(1), Fraction(1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1), "paper"),
        ("P4_indep (a=2, b1=3, b3=-1, nu=1/2, g=-2, lam=1, kappa=3/2; B=b1-3a*nu=0!)", Fraction(2), Fraction(3), Fraction(-1), Fraction(1, 2), Fraction(-2), Fraction(1), Fraction(3, 2), "corr"),
    ]
    for label, a, b1, b3, nu, gamma, lam, kappa, which in cases:
        A2, c, b, b2_p, b2_c = exact_params(a, b1, b3, nu, gamma, lam, kappa)
        b2 = b2_p if which == "paper" else b2_c
        A = math.sqrt(float(A2))
        max_an = max(abs(residual_analytic(x, t, float(a), float(b), float(c), A, float(kappa), float(b1), float(b2), float(b3), float(nu), float(gamma), float(lam))) for x, t in test_pts)
        max_fd = max(abs(residual_fd(x, t, float(a), float(b), float(c), A, float(kappa), float(b1), float(b2), float(b3), float(nu), float(gamma), float(lam), h=0.01)) for x, t in test_pts)
        max_fd2 = max(abs(residual_fd(x, t, float(a), float(b), float(c), A, float(kappa), float(b1), float(b2), float(b3), float(nu), float(gamma), float(lam), h=0.005)) for x, t in test_pts)
        print(f"{label}: A^2={A2}, c={c}, b={b}, b2={b2}, max|R_exact|={max_an:.3e}, max|R_FD(h=0.01)|={max_fd:.3e}, max|R_FD(h=0.005)|={max_fd2:.3e}", flush=True)

    # R2 analytic residual at xi=0
    A2_1, _, _, b2_p1, b2_c1 = exact_params(Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1))
    r2_exact_0 = abs(float(b2_p1 - b2_c1)) * (math.sqrt(float(A2_1)) ** 3)
    print(f"R2 analytic |R(xi=0)| = |2*a*g|*A^3 = {r2_exact_0:.12f} (3*sqrt(3)/4 = {3*math.sqrt(3)/4:.12f})", flush=True)

    # R3: kappa=2 profile with kappa=1 amplitude
    A2_2, c2, b2_k2, _, b2_c2 = exact_params(Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2), Fraction(-1), Fraction(-1, 2), Fraction(2))
    max_r3 = max(abs(residual_analytic(x, t, 1.0, float(b2_k2), float(c2), math.sqrt(float(A2_1)), 2.0, 1.0, float(b2_c2), 1.0, 0.5, -1.0, -0.5)) for x, t in test_pts)
    print(f"R3 (kappa=2 with kappa=1 A^2=3/4): max|R_exact| = {max_r3:.6f}", flush=True)

    # P4 with paper Eq.(10) beta2 when B=0
    A2_4, c4, b4, b2_p4, b2_c4 = exact_params(Fraction(2), Fraction(3), Fraction(-1), Fraction(1, 2), Fraction(-2), Fraction(1), Fraction(3, 2))
    max_p4_paper = max(abs(residual_analytic(x, t, 2.0, float(b4), float(c4), math.sqrt(float(A2_4)), 1.5, 3.0, float(b2_p4), -1.0, 0.5, -2.0, 1.0)) for x, t in test_pts)
    print(f"P4_indep with paper Eq.(10) b2={b2_p4} (vs corr {b2_c4}): max|R_exact|={max_p4_paper:.6f}", flush=True)

    print("\n== 3. Fig. 1-4 caption parameter check ==", flush=True)
    a3, b13, b33, nu3, g3, lam3 = Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2), Fraction(1), Fraction(1)
    sign_cond = 6 * nu3 / (3 * g3 + 2 * lam3)
    _, _, _, b2_p3, b2_c3 = exact_params(a3, b13, b33, nu3, g3, lam3, Fraction(1))
    print(f"6*nu/(3*g+2*lam) = {sign_cond} (sqrt = {math.sqrt(float(sign_cond)):.6f}), A^2(eq.22/25) = {-sign_cond}", flush=True)
    print(f"b2_paper(10) = {b2_p3}, b2_rederived = {b2_c3}, caption = 1/2", flush=True)

    print("\n== 4. Norm and norm budget dN/dt = int 2 Re(conj(q)*q_t) dx at t=0 (exact analytic derivs) ==", flush=True)
    A2_p1, c_p1, b_p1, _, b2_p1_corr = exact_params(Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1))
    A_p1 = math.sqrt(float(A2_p1))
    a_f, b_f, c_f, k_f = 1.0, float(b_p1), float(c_p1), 1.0
    b1_f, b2_f, b3_f, nu_f, g_f, lam_f = 1.0, float(b2_p1_corr), 1.0, 0.5, -1.0, -0.5

    def rho_p1(x):
        return (A_p1 * sech(x)) ** 2

    N_num = simpson(rho_p1)
    print(f"P1 N numeric = {N_num:.15f}, exact 2*A^2/kappa = {float(2*A2_p1):.15f}", flush=True)

    def term_rate(name, qt_fn):
        return simpson(lambda x: 2.0 * (analytic_q_and_derivs(x, 0.0, a_f, b_f, c_f, A_p1, k_f)[0].conjugate() * qt_fn(x)).real)

    def make_qt(idx, coef):
        def qt(x):
            q, _, qx, qxx, qxxx, abs2, abs2_x, q_abs2_x = analytic_q_and_derivs(x, 0.0, a_f, b_f, c_f, A_p1, k_f)
            if idx == "b1":
                return 1j * coef * qxx
            if idx == "b2":
                return 1j * coef * q * abs2
            if idx == "b3":
                return coef * qx
            if idx == "nu":
                return -coef * qxxx
            if idx == "g":
                return coef * q_abs2_x
            if idx == "lam":
                return coef * q * abs2_x
        return qt

    for name, idx, coef in [
        ("i*b1*q_xx", "b1", b1_f),
        ("i*b2*q|q|^2", "b2", b2_f),
        ("b3*q_x", "b3", b3_f),
        ("-nu*q_xxx", "nu", nu_f),
        ("g*(q|q|^2)_x", "g", g_f),
        ("lam*q(|q|^2)_x", "lam", lam_f),
    ]:
        print(f"  {name:16s}: dN/dt = {term_rate(name, make_qt(idx, coef)):+.3e}", flush=True)

    # Extensions: real potential V(x), linear loss i*delta*q, complex beta2 = b2 + i*eta
    V_rate = simpson(lambda x: 2.0 * (analytic_q_and_derivs(x, 0.0, a_f, b_f, c_f, A_p1, k_f)[0].conjugate() * (1j * (3.0 * math.exp(-x * x) - 1.0) * analytic_q_and_derivs(x, 0.0, a_f, b_f, c_f, A_p1, k_f)[0])).real)
    delta = 0.1
    loss_rate = simpson(lambda x: -2.0 * delta * rho_p1(x))
    eta = 0.1
    eta_rate = simpson(lambda x: -2.0 * eta * (rho_p1(x) ** 2))
    print(f"  real V(x)q      : dN/dt = {V_rate:+.3e}", flush=True)
    print(f"  +i*delta*q (0.1): dN/dt = {loss_rate:.12f} vs -2*delta*N = {-2*delta*float(2*A2_p1):.12f}", flush=True)
    print(f"  +i*eta*q|q|^2   : dN/dt = {eta_rate:.12f} vs -2*eta*(4/3)*A^4 = {-2*eta*(4/3)*float(A2_p1)**2:.12f}", flush=True)

    # kappa=2 norm
    N_k2 = simpson(lambda x: (math.sqrt(float(A2_2)) * sech(2.0 * x)) ** 2)
    print(f"P2 (kappa=2) N numeric = {N_k2:.12f}, exact -12*nu*kappa/(3g+2lam) = {float(-12*Fraction(1,2)*2/(3*Fraction(-1)+2*Fraction(-1,2))):.12f}", flush=True)

    # Check exact residual of dN/dt with t != 0 (t = 1.5) for P1
    t_test = 1.5
    N_t = simpson(lambda x: abs(analytic_q_and_derivs(x, t_test, a_f, b_f, c_f, A_p1, k_f)[0]) ** 2)
    print(f"P1 N(t=1.5) = {N_t:.15f} (shift invariance)", flush=True)


if __name__ == "__main__":
    main()
