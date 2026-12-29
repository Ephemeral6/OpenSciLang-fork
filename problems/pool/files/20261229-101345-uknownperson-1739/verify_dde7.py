"""Independent verification of temporal convergence orders for cylindrical nonlinear diffusion schemes.

PDE: u_t = (1/r) * d_r(r * lambda(u) * u_r) = lambda(u) * (u_rr + u_r/r) + lambda'(u) * u_r^2
Manufactured exact solution for lambda(u) = u:
    s = t + 1
    u(t, r) = 2 / sqrt(s) - r^2 / (8 * s)
Note: u is quadratic in r, so standard 2nd-order spatial differences (including the
symmetry-mirror axis stencil 4*(u_1 - u_0)/dr^2 at r=0) are spatially exact.
"""

import math
from typing import Callable, List
import numpy as np
from scipy.special import j0


def u_exact_b(t: float, r: np.ndarray) -> np.ndarray:
    s = t + 1.0
    return 2.0 / math.sqrt(s) - (r * r) / (8.0 * s)


def ut_exact_b(t: float, r: np.ndarray) -> np.ndarray:
    s = t + 1.0
    return -s ** (-1.5) + (r * r) / (8.0 * s * s)


def ur_exact_b(t: float, r: np.ndarray) -> np.ndarray:
    s = t + 1.0
    return -r / (4.0 * s)


def urr_exact_b(t: float, r: np.ndarray) -> np.ndarray:
    s = t + 1.0
    return np.full_like(r, -1.0 / (4.0 * s), dtype=float)


def pde_residual_check() -> None:
    """Section A: Verify exact solution satisfies PDE using central FD in time."""
    h = 1e-4
    print("=== A. Manufactured solution PDE residual check (h=1e-4) ===")
    for t in (0.0, 0.1, 0.25, 0.5):
        r_vals = np.array([0.0, 0.3, 0.5, 0.8, 1.0])
        u = u_exact_b(t, r_vals)
        ur = ur_exact_b(t, r_vals)
        urr = urr_exact_b(t, r_vals)
        # (1/r) d_r(r u u_r) = u*(u_rr + u_r/r) + u_r^2; at r=0 limit u_r/r = u_rr
        ur_over_r = np.where(r_vals == 0.0, urr, ur / np.where(r_vals == 0.0, 1.0, r_vals))
        rhs = u * (urr + ur_over_r) + ur * ur
        ut_ex = ut_exact_b(t, r_vals)
        ut_fd = (u_exact_b(t + h, r_vals) - u_exact_b(t - h, r_vals)) / (2.0 * h)
        # Analytical u_ttt = -(15/4) * s^(-7/2) + (3/4) * r^2 / s^4
        s = t + 1.0
        uttt = -3.75 * s ** (-3.5) + 0.75 * (r_vals * r_vals) / (s ** 4)
        fd_err = (h * h / 6.0) * uttt
        print(
            f"t={t:.2f}: max|ut_ex - rhs|={np.max(np.abs(ut_ex - rhs)):.2e}, "
            f"max|ut_fd - rhs|={np.max(np.abs(ut_fd - rhs)):.2e}"
        )
        if t == 0.1:
            idx = 1  # r=0.3
            print(
                f"  at t=0.1, r=0.3: ut_fd - rhs = {ut_fd[idx] - rhs[idx]:+.4e}, "
                f"h^2*u_ttt/6 = {fd_err[idx]:+.4e}"
            )


def thomas_solve(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Fast O(n) tridiagonal solver (a: subdiag len n-1, b: diag len n, c: superdiag len n-1)."""
    n = len(b)
    cp = np.empty(n - 1, dtype=float)
    dp = np.empty(n, dtype=float)
    denom = b[0]
    cp[0] = c[0] / denom
    dp[0] = d[0] / denom
    for i in range(1, n - 1):
        denom = b[i] - a[i - 1] * cp[i - 1]
        cp[i] = c[i] / denom
        dp[i] = (d[i] - a[i - 1] * dp[i - 1]) / denom
    denom = b[n - 1] - a[n - 2] * cp[n - 2]
    dp[n - 1] = (d[n - 1] - a[n - 2] * dp[n - 2]) / denom
    x = np.empty(n, dtype=float)
    x[n - 1] = dp[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def solve_newton_tridiag(res_fn: Callable[[np.ndarray], np.ndarray], u_init: np.ndarray, tol: float = 1e-13, max_it: int = 30) -> np.ndarray:
    """Solve nonlinear system R(u) = 0 with 3-color finite-difference Jacobian and Thomas solver."""
    u = u_init.copy()
    n = len(u)
    eps = 1e-7
    for _ in range(max_it):
        r0 = res_fn(u)
        norm_r = float(np.max(np.abs(r0)))
        if norm_r < tol:
            return u
        a = np.zeros(n - 1, dtype=float)
        b = np.zeros(n, dtype=float)
        c = np.zeros(n - 1, dtype=float)
        for color in range(3):
            cols = np.arange(color, n, 3)
            if len(cols) == 0:
                continue
            du = np.zeros(n, dtype=float)
            du[cols] = eps
            rp = res_fn(u + du)
            rm = res_fn(u - du)
            diff = (rp - rm) / (2.0 * eps)
            for j in cols:
                b[j] = diff[j]
                if j - 1 >= 0:
                    c[j - 1] = diff[j - 1]
                if j + 1 < n:
                    a[j] = diff[j + 1]
        step = thomas_solve(a, b, c, -r0)
        u = u + step
        if float(np.max(np.abs(step))) < tol:
            return u
    raise RuntimeError(f"Newton did not converge, residual={float(np.max(np.abs(res_fn(u)))):.3e}")


def step_residual(
    u_new: np.ndarray,
    u_old: np.ndarray,
    u_b_new: float,
    u_b_old: float,
    r: np.ndarray,
    dr: float,
    dt: float,
    scheme: str,
    lam_fn: Callable[[np.ndarray], np.ndarray],
    dlam_fn: Callable[[np.ndarray], np.ndarray],
) -> np.ndarray:
    """Compute single-step residual for unknowns at nodes j = 0, ..., N-1.

    Schemes:
    - 'std': Eq. (25) interior CN for u with lagged lambda and lambda', corrected axis coeff=2 at r=0.
    - 'std_printed30': Same as 'std' but printed Eq. (30) at r=0 (coeff=1 instead of 2).
    - 'alt': Eq. (28) interior with lagged lambda, lambda', and lagged u_r in u_r/r and u_r^2; Eq. (33) at r=0 (coeff=2).
    - 'cn': Full midpoint Crank-Nicolson (lambda and lambda' evaluated at 0.5*(u_old + u_new)).
    """
    n = len(u_old)
    res = np.empty(n, dtype=float)
    q = dt / (dr * dr)

    # Full arrays including boundary node j=N
    uo = np.empty(n + 1, dtype=float)
    un = np.empty(n + 1, dtype=float)
    uo[:n] = u_old
    uo[n] = u_b_old
    un[:n] = u_new
    un[n] = u_b_new

    # Axis r=0
    lam0_old = float(lam_fn(u_old[0:1])[0])
    lam0_mid = float(lam_fn(np.array([0.5 * (u_old[0] + u_new[0])]))[0])
    if scheme == "std_printed30":
        # Eq. (30) as printed: (u_old - u_new) + lam_old * q * (un[1] + uo[1] - un[0] - uo[0]) = 0
        # i.e. (u_new - u_old)/dt = (lam_old/dr^2)*(un[1]+uo[1]-un[0]-uo[0]) (missing factor 2!)
        res[0] = (un[0] - uo[0]) - lam0_old * q * ((un[1] - un[0]) + (uo[1] - uo[0]))
    elif scheme in ("std", "alt"):
        # Corrected Eq. (33): factor 2 * lam_old * q * ((un[1]-un[0]) + (uo[1]-uo[0]))
        # Equivalent to (u_new - u_old)/dt = 2*lam_old * 2*(u_avg[1] - u_avg[0])/dr^2 = lam_old * 4*(u_avg[1]-u_avg[0])/dr^2
        res[0] = (un[0] - uo[0]) - 2.0 * lam0_old * q * ((un[1] - un[0]) + (uo[1] - uo[0]))
    elif scheme == "cn":
        res[0] = (un[0] - uo[0]) - 2.0 * lam0_mid * q * ((un[1] - un[0]) + (uo[1] - uo[0]))
    else:
        raise ValueError(scheme)

    # Interior nodes j = 1, ..., N-1
    j = np.arange(1, n)
    rj = r[j]
    u_old_j = uo[j]
    u_new_j = un[j]
    u_mid_j = 0.5 * (u_old_j + u_new_j)
    u_avg = 0.5 * (un + uo)

    du2_avg = (u_avg[j + 1] - 2.0 * u_avg[j] + u_avg[j - 1]) / (dr * dr)
    du1_avg = (u_avg[j + 1] - u_avg[j - 1]) / (2.0 * dr)
    du1_old = (uo[j + 1] - uo[j - 1]) / (2.0 * dr)

    if scheme in ("std", "std_printed30"):
        lam = lam_fn(u_old_j)
        dlam = dlam_fn(u_old_j)
        rhs = lam * (du2_avg + du1_avg / rj) + dlam * (du1_avg * du1_avg)
    elif scheme == "alt":
        lam = lam_fn(u_old_j)
        dlam = dlam_fn(u_old_j)
        # Lagged first derivatives in u_r/r and gamma*u_r^2
        rhs = lam * (du2_avg + du1_old / rj) + dlam * (du1_old * du1_old)
    elif scheme == "cn":
        lam = lam_fn(u_mid_j)
        dlam = dlam_fn(u_mid_j)
        rhs = lam * (du2_avg + du1_avg / rj) + dlam * (du1_avg * du1_avg)
    else:
        raise ValueError(scheme)

    res[1:] = (u_new_j - u_old_j) - dt * rhs
    return res


def local_truncation_check() -> None:
    """Section B: Check LTE / dt at t=0.25, r=0.5, dr=0.05 against leading-order asymptotic formula."""
    print("\n=== B. Local truncation error check (t=0.25, r=0.5, dr=0.05) ===")
    t = 0.25
    r0 = 0.5
    dr = 0.05
    s = t + 1.0
    # Exact derivatives at (t, r0)
    u = 2.0 / math.sqrt(s) - r0 * r0 / (8.0 * s)
    ut = -s ** (-1.5) + r0 * r0 / (8.0 * s * s)
    ur = -r0 / (4.0 * s)
    urr = -1.0 / (4.0 * s)
    urt = r0 / (4.0 * s * s)
    urrt = 1.0 / (4.0 * s * s)
    # Note: u_ttt is unneeded for leading O(dt) term of lagged terms.
    # For std (lagging lambda(u)=u and lambda'(u)=1):
    # u_avg = u(t+dt/2) + O(dt^2); lam(u(t)) = u(t+dt/2) - (dt/2)*u_t + O(dt^2)
    # So tau_std = (u(t+dt)-u(t))/dt - rhs_std
    #            = + (dt/2) * u_t * (lambda'*(u_rr + u_r/r) + lambda''*u_r^2) + O(dt^2)
    # Here lambda=u, lambda'=1, lambda''=0, u_rr + u_r/r = -1/(2s)
    def _lead(t_eval: float):
        s_e = t_eval + 1.0
        u_e = 2.0 / math.sqrt(s_e) - r0 * r0 / (8.0 * s_e)
        ut_e = -s_e ** (-1.5) + r0 * r0 / (8.0 * s_e * s_e)
        ur_e = -r0 / (4.0 * s_e)
        urr_e = -1.0 / (4.0 * s_e)
        urt_e = r0 / (4.0 * s_e * s_e)
        ls = 0.5 * ut_e * (urr_e + ur_e / r0)
        la = ls + 0.5 * (u_e * (urt_e / r0) + 2.0 * ur_e * urt_e)
        return ls, la

    lead_std, lead_alt = _lead(t)
    lead_std_mid, lead_alt_mid = _lead(t + 0.5 * 1e-4)
    print(f"Theoretical leading at t=0.25:    tau_std/dt = {lead_std:+.7f}, tau_alt/dt = {lead_alt:+.7f}")
    print(f"Theoretical leading at t=0.25005: tau_std/dt = {lead_std_mid:+.7f}, tau_alt/dt = {lead_alt_mid:+.7f}")
    for dt in (1e-2, 1e-3, 1e-4):
        r_st = np.array([r0 - dr, r0, r0 + dr])
        uo = u_exact_b(t, r_st)
        un = u_exact_b(t + dt, r_st)
        ua = 0.5 * (uo + un)
        du2 = (ua[2] - 2.0 * ua[1] + ua[0]) / (dr * dr)
        du1_a = (ua[2] - ua[0]) / (2.0 * dr)
        du1_o = (uo[2] - uo[0]) / (2.0 * dr)
        lhs = (un[1] - uo[1]) / dt
        rhs_std = uo[1] * (du2 + du1_a / r0) + du1_a * du1_a
        rhs_alt = uo[1] * (du2 + du1_o / r0) + du1_o * du1_o
        tau_std = lhs - rhs_std
        tau_alt = lhs - rhs_alt
        rel_std = abs(tau_std / dt - lead_std) / abs(lead_std)
        rel_alt = abs(tau_alt / dt - lead_alt) / abs(lead_alt)
        print(
            f"dt={dt:.0e}: tau_std/dt={tau_std/dt:+.7f} (rel={rel_std:.2e}), "
            f"tau_alt/dt={tau_alt/dt:+.7f} (rel={rel_alt:.2e})"
        )


def run_convergence(n: int, t_end: float, m_list: List[int], scheme: str) -> List[float]:
    dr = 1.0 / n
    r = np.linspace(0.0, 1.0, n + 1)
    lam_fn = lambda u: u
    dlam_fn = lambda u: np.ones_like(u)
    errs = []
    for m in m_list:
        dt = t_end / m
        u = u_exact_b(0.0, r[:n])
        for k in range(m):
            t0 = k * dt
            t1 = (k + 1) * dt
            ub0 = float(u_exact_b(t0, np.array([1.0]))[0])
            ub1 = float(u_exact_b(t1, np.array([1.0]))[0])
            u_old = u.copy()
            u = solve_newton_tridiag(
                lambda un: step_residual(un, u_old, ub1, ub0, r, dr, dt, scheme, lam_fn, dlam_fn),
                u_old,
            )
        u_ex = u_exact_b(t_end, r[:n])
        errs.append(float(np.max(np.abs(u - u_ex))))
    return errs


def print_table(label: str, n: int, m_list: List[int], t_end: float = 0.5) -> None:
    print(f"\n=== {label} (N={n}, T={t_end}) ===")
    e_std = run_convergence(n, t_end, m_list, "std")
    e_alt = run_convergence(n, t_end, m_list, "alt")
    e_cn = run_convergence(n, t_end, m_list, "cn")
    print(f"{'M':>5} {'q=dt/dr2':>9} | {'std(corr)':>11} {'p':>6} | {'alt':>11} {'p':>6} | {'CN':>11} {'p':>6}")
    dr = 1.0 / n
    for i, m in enumerate(m_list):
        dt = t_end / m
        q = dt / (dr * dr)
        if i == 0:
            ps = pa = pc = "  --  "
        else:
            ratio = math.log(m_list[i] / m_list[i - 1])
            ps = f"{math.log(e_std[i-1]/e_std[i])/ratio:6.3f}"
            pa = f"{math.log(e_alt[i-1]/e_alt[i])/ratio:6.3f}"
            pc = f"{math.log(e_cn[i-1]/e_cn[i])/ratio:6.3f}"
        print(f"{m:5d} {q:9.2f} | {e_std[i]:11.4e} {ps} | {e_alt[i]:11.4e} {pa} | {e_cn[i]:11.4e} {pc}")


def printed_eq30_check() -> None:
    print("\n=== F. Printed Eq. (30) (missing factor 2 at r=0), N=20, T=0.5 ===")
    n = 20
    dr = 1.0 / n
    r = np.linspace(0.0, 1.0, n + 1)
    t_end = 0.5
    m_list = [20, 80, 320, 1280]
    errs0 = []
    lam_fn = lambda u: u
    dlam_fn = lambda u: np.ones_like(u)
    for m in m_list:
        dt = t_end / m
        u = u_exact_b(0.0, r[:n])
        for k in range(m):
            t0 = k * dt
            t1 = (k + 1) * dt
            ub0 = float(u_exact_b(t0, np.array([1.0]))[0])
            ub1 = float(u_exact_b(t1, np.array([1.0]))[0])
            u_old = u.copy()
            u = solve_newton_tridiag(
                lambda un: step_residual(un, u_old, ub1, ub0, r, dr, dt, "std_printed30", lam_fn, dlam_fn),
                u_old,
            )
        u_ex0 = float(u_exact_b(t_end, np.array([0.0]))[0])
        errs0.append(abs(float(u[0]) - u_ex0))
    for i, m in enumerate(m_list):
        if i == 0:
            p = "  --  "
        else:
            p = f"{math.log(errs0[i-1]/errs0[i])/math.log(m_list[i]/m_list[i-1]):6.3f}"
        print(f"M={m:4d}: |err(r=0)| = {errs0[i]:.4e}, p = {p}")


def bessel_const_lambda_check() -> None:
    """Section G: Constant lambda=1 control with Bessel J0(mu_1 * r) exact mode."""
    print("\n=== G. Constant lambda=1 Bessel J0 control (N=20, T=0.5, ref M=20480) ===")
    mu1 = 2.404825557695773  # first zero of J0
    n = 20
    dr = 1.0 / n
    r = np.linspace(0.0, 1.0, n + 1)
    t_end = 0.5
    lam_fn = lambda u: np.ones_like(u)
    dlam_fn = lambda u: np.zeros_like(u)

    def run_bessel(m: int, scheme: str) -> np.ndarray:
        dt = t_end / m
        u = j0(mu1 * r[:n])
        for _ in range(m):
            u_old = u.copy()
            u = solve_newton_tridiag(
                lambda un: step_residual(un, u_old, 0.0, 0.0, r, dr, dt, scheme, lam_fn, dlam_fn),
                u_old,
                tol=1e-14,
            )
        return u

    ref_std = run_bessel(20480, "std")
    ref_alt = run_bessel(20480, "alt")
    m_list = [20, 40, 80, 160, 320]
    es = [float(np.max(np.abs(run_bessel(m, "std") - ref_std))) for m in m_list]
    ea = [float(np.max(np.abs(run_bessel(m, "alt") - ref_alt))) for m in m_list]
    for i, m in enumerate(m_list):
        if i == 0:
            ps = pa = "  --  "
        else:
            ps = f"{math.log(es[i-1]/es[i])/math.log(2):6.3f}"
            pa = f"{math.log(ea[i-1]/ea[i])/math.log(2):6.3f}"
        print(f"M={m:3d}: std err={es[i]:.4e} (p={ps}) | alt err={ea[i]:.4e} (p={pa})")


def main() -> None:
    pde_residual_check()
    local_truncation_check()
    print_table("C. Main convergence test", 20, [20, 40, 80, 160, 320])
    print_table("D. Sensitivity test", 10, [20, 40, 80, 160, 320])
    print_table("E. Sensitivity test", 40, [20, 40, 80, 160, 320])
    printed_eq30_check()
    bessel_const_lambda_check()


if __name__ == "__main__":
    main()
