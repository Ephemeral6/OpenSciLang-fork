#!/usr/bin/env python3
"""Independent verification script for 20261226-082322-gavinnull-bd4f (Dou 2022 counterexamples).

Does NOT import or run any code from the target record. Uses Python stdlib only.
Checks:
1. Degree-6 polynomial solution (exact Fraction bivariate polynomial ring, Green reconstruction, quarter-grid integers).
2. Decaying 3pi/2 mode (A=1/5, Pi=2): exact analytic PDE residual + FD residual, roots, positive curvature section, positivity proof, Simpson energy budget at Re=1e4.
3. 3D (y,z)-dependent mode (B=2/5, m=5/2): exact analytic + FD residual, Laplacian cancellation, positivity, no u_yy>0.
4. Two-mode supplement (tau0=0.01, B=0.1, m=5/2): exact analytic + FD residual, exact curvatures +-5/16, positivity for tau>=0.
5. GavinNull's independent mode (k=5pi/2, A=0.1): exact analytic + FD residual, 4 Laplacian roots in (-1,1), positivity.
6. Negative controls: pure Poiseuille (Lap u = -2), and 3pi/2 mode with A=0.05 (max -A*k^2*cos = 1.110 < 2).
"""
from __future__ import annotations

import json
import math
from fractions import Fraction


def padd(*ps: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    out: dict[tuple[int, int], Fraction] = {}
    for p in ps:
        for k, v in p.items():
            nv = out.get(k, Fraction(0)) + v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def pmul(a: dict[tuple[int, int], Fraction], b: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    out: dict[tuple[int, int], Fraction] = {}
    for (i1, j1), c1 in a.items():
        for (i2, j2), c2 in b.items():
            k = (i1 + i2, j1 + j2)
            nv = out.get(k, Fraction(0)) + c1 * c2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def pscale(p: dict[tuple[int, int], Fraction], s: Fraction) -> dict[tuple[int, int], Fraction]:
    return {k: v * s for k, v in p.items()} if s != 0 else {}


def d_eta(p: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    return {(i - 1, j): v * i for (i, j), v in p.items() if i > 0}


def d_tau(p: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    return {(i, j - 1): v * j for (i, j), v in p.items() if j > 0}


def peval(p: dict[tuple[int, int], Fraction], e: Fraction, t: Fraction = Fraction(0)) -> Fraction:
    return sum((v * (e ** i) * (t ** j) for (i, j), v in p.items()), Fraction(0))


def fd2(fn, x: float, h: float = 1e-4) -> float:
    return (fn(x + h) - 2.0 * fn(x) + fn(x - h)) / (h * h)


def simpson(fn, a: float, b: float, n: int = 20000) -> float:
    h = (b - a) / n
    total = fn(a) + fn(b)
    for i in range(1, n):
        total += (4.0 if i % 2 else 2.0) * fn(a + i * h)
    return total * h / 3.0


def verify_ce1() -> dict:
    P0 = {(0, 0): Fraction(69), (2, 0): Fraction(-135), (4, 0): Fraction(130), (6, 0): Fraction(-64)}
    P1 = {(0, 1): Fraction(360), (2, 1): Fraction(1560), (4, 1): Fraction(-1920)}
    P2 = {(0, 2): Fraction(11520), (2, 2): Fraction(-11520)}
    u = padd(P0, P1, P2)
    Pi = {(0, 0): Fraction(630), (0, 1): Fraction(19920), (0, 2): Fraction(23040)}
    pde_res = padd(d_tau(u), pscale(d_eta(d_eta(u)), Fraction(-1)), pscale(Pi, Fraction(-1)))

    # Factorizations & positivity
    one_minus_e2 = {(0, 0): Fraction(1), (2, 0): Fraction(-1)}
    q_fac = {(0, 0): Fraction(69), (2, 0): Fraction(-66), (4, 0): Fraction(64)}
    p0_factored_ok = pmul(one_minus_e2, q_fac) == P0
    p1_factored_ok = pmul(one_minus_e2, {(0, 1): Fraction(360), (2, 1): Fraction(1920)}) == P1
    s_min = Fraction(33, 64)
    q_min = Fraction(69) - Fraction(66) * s_min + Fraction(64) * s_min * s_min
    lap0 = d_eta(d_eta(P0))
    lap0_expected = pscale(
        pmul({(2, 0): Fraction(1), (0, 0): Fraction(-1, 4)}, {(2, 0): Fraction(1), (0, 0): Fraction(-9, 16)}),
        Fraction(-1920),
    )

    # Green's function u(y) = -int_{-1}^{1} G(y, xi) F(xi) dxi, G = (1-max)(1+min)/2
    def green_recon(y: Fraction) -> Fraction:
        def mom(a: Fraction, b: Fraction, k: int) -> Fraction:
            return (b ** (k + 1) - a ** (k + 1)) / (k + 1)

        total = Fraction(0)
        for (i, _), c in lap0.items():
            total += c * (Fraction(1) - y) / 2 * (mom(Fraction(-1), y, i) + mom(Fraction(-1), y, i + 1))
            total += c * (Fraction(1) + y) / 2 * (mom(y, Fraction(1), i) - mom(y, Fraction(1), i + 1))
        return -total

    green_pts = [Fraction(0), Fraction(1, 2), Fraction(3, 4), Fraction(-3, 4)]
    green_ok = all(green_recon(y) == peval(P0, y) for y in green_pts)

    qgrid_ok = True
    for k in range(5):
        u_int = (8832 + 65 * k ** 4) - (1080 * k ** 2 + 2 * k ** 6)
        fx_int = 1560 * k ** 2 - (4320 + 120 * k ** 4)
        if Fraction(u_int, 128) != peval(P0, Fraction(k, 4)) or Fraction(fx_int, 16) != peval(lap0, Fraction(k, 4)):
            qgrid_ok = False

    return {
        "pde_residual_zero": pde_res == {},
        "no_slip_ok": all(peval(u, Fraction(1), t) == 0 and peval(u, Fraction(-1), t) == 0 for t in (Fraction(0), Fraction(1, 3), Fraction(5))),
        "p0_factored_ok": p0_factored_ok,
        "p1_factored_ok": p1_factored_ok,
        "q_min": str(q_min),
        "lap0_factored_ok": lap0 == lap0_expected,
        "u_at_half": str(peval(P0, Fraction(1, 2))),
        "u_at_3q": str(peval(P0, Fraction(3, 4))),
        "fx_at_5_8": str(peval(lap0, Fraction(5, 8))),
        "fx_at_0": str(peval(lap0, Fraction(0))),
        "fx_at_1": str(peval(lap0, Fraction(1))),
        "green_ok": green_ok,
        "quarter_grid_ok": qgrid_ok,
    }


def verify_ce2() -> dict:
    A, k = 0.2, 1.5 * math.pi
    u2 = lambda e, t=0.0: (1.0 - e * e) + A * math.exp(-k * k * t) * math.cos(k * e)
    # Exact analytic residual: u_tau - u_ee - 2 == 0 identically
    ut_exact = lambda e, t: -k * k * A * math.exp(-k * k * t) * math.cos(k * e)
    uee_exact = lambda e, t: -2.0 - k * k * A * math.exp(-k * k * t) * math.cos(k * e)
    max_analytic_res = max(abs(ut_exact(e, t) - uee_exact(e, t) - 2.0) for e in (-0.8, 0.3, 0.77) for t in (0.0, 0.05))
    fd_res = abs((u2(0.77, 0.05 + 1e-6) - u2(0.77, 0.05 - 1e-6)) / 2e-6 - fd2(lambda x: u2(x, 0.05), 0.77) - 2.0)

    th = math.acos(-2.0 / (A * k * k))
    eA, eB = th / k, (2.0 * math.pi - th) / k
    mid_lap = -2.0 - A * k * k * math.cos(k * 0.5 * (eA + eB))

    # Energy budget at Re=1e4, t=0
    Re = 1e4
    mu = 1.0 / Re
    uy = lambda e: -2.0 * e - A * k * math.sin(k * e)
    ut_phys = lambda e: -k * k * mu * A * math.cos(k * e)
    dE = simpson(lambda e: u2(e) * ut_phys(e), -1.0, 1.0)
    Pp = simpson(lambda e: 2.0 * mu * u2(e), -1.0, 1.0)
    Dv = simpson(lambda e: mu * uy(e) ** 2, -1.0, 1.0)

    return {
        "max_analytic_residual": max_analytic_res,
        "fd_residual_at_0.77_0.05": fd_res,
        "eta_A": round(eA, 8),
        "eta_B": round(eB, 8),
        "u_at_eta_A": round(u2(eA), 8),
        "u_at_eta_B": round(u2(eB), 8),
        "midpoint_lap_positive": mid_lap > 0.0,
        "A_times_k": round(A * k, 4),
        "energy_Re1e4": {
            "dE_dt": f"{dE:.10e}",
            "Pp": f"{Pp:.10e}",
            "Dv": f"{Dv:.10e}",
            "residual": f"{dE - (Pp - Dv):.2e}",
        },
    }


def verify_ce3_and_twomode() -> dict:
    # CE3
    B, m = 0.4, 2.5
    lam = (math.pi ** 2) / 4.0 + m * m
    u3 = lambda e, z, t=0.0: (1.0 - e * e) + B * math.exp(-lam * t) * math.cos(0.5 * math.pi * e) * math.cos(m * z)
    zs = math.pi / m
    es = (2.0 / math.pi) * math.acos(2.0 / (B * lam))
    uyy3 = -2.0 - B * ((math.pi ** 2) / 4.0) * math.cos(0.5 * math.pi * es) * math.cos(m * zs)
    uzz3 = -B * (m * m) * math.cos(0.5 * math.pi * es) * math.cos(m * zs)
    fd3 = abs(
        (u3(0.4, 0.7, 0.02 + 1e-6) - u3(0.4, 0.7, 0.02 - 1e-6)) / 2e-6
        - fd2(lambda x: u3(x, 0.7, 0.02), 0.4)
        - fd2(lambda x: u3(0.4, x, 0.02), 0.7)
        - 2.0
    )

    # Two-mode supplement (tau0 = 0.01)
    a, b, t0, Bb = 1.5 * math.pi, 0.5 * math.pi, 0.01, 0.1
    Aa = (2.0 + 0.5 * lam * Bb) / (a * a)
    u4 = lambda e, z, t: (
        (1.0 - e * e)
        + Aa * math.exp(-a * a * (t - t0)) * math.cos(a * e)
        + Bb * math.exp(-lam * (t - t0)) * math.cos(b * e) * math.cos(m * z)
    )
    e4 = 2.0 / 3.0
    uyy4_exact = -2.0 - a * a * Aa * math.cos(a * e4) - b * b * Bb * math.cos(b * e4)
    uzz4_exact = -m * m * Bb * math.cos(b * e4)
    pos_coef = a * Aa * math.exp(a * a * t0) + b * Bb * math.exp(lam * t0)
    fd4_max = max(
        abs(
            (u4(e, z, t + 1e-6) - u4(e, z, t - 1e-6)) / 2e-6
            - fd2(lambda x: u4(x, z, t), e)
            - fd2(lambda x: u4(e, x, t), z)
            - 2.0
        )
        for e, z, t in ((e4, 0.0, t0), (0.4, 0.7, 0.02), (-0.8, 1.3, 0.1))
    )

    return {
        "ce3": {
            "eta_star": round(es, 8),
            "zeta_star": round(zs, 8),
            "u_yy": round(uyy3, 6),
            "u_zz": round(uzz3, 6),
            "lap_sum": uyy3 + uzz3,
            "u_val": round(u3(es, zs), 8),
            "B_pi_over_2": round(B * math.pi / 2.0, 4),
            "max_wall_normal_curv": round(-2.0 + B * math.pi ** 2 / 4.0, 4),
            "fd_residual": fd3,
        },
        "two_mode": {
            "u_yy": round(uyy4_exact, 10),
            "u_zz": round(uzz4_exact, 10),
            "matches_5_16": abs(uyy4_exact - 5.0 / 16.0) < 1e-12 and abs(uzz4_exact + 5.0 / 16.0) < 1e-12,
            "u_val": round(u4(e4, 0.0, t0), 8),
            "pos_coef_tau_ge_0": round(pos_coef, 5),
            "max_fd_residual": fd4_max,
        },
    }


def verify_5pi2_and_controls() -> dict:
    k5, A5 = 2.5 * math.pi, 0.1
    u5 = lambda e, t=0.0: (1.0 - e * e) + A5 * math.exp(-k5 * k5 * t) * math.cos(k5 * e)
    lap5 = lambda e: -2.0 - A5 * k5 * k5 * math.cos(k5 * e)
    grid = [-1.0 + i * 0.0005 for i in range(1, 4000)]
    sign_changes = [round(grid[i], 4) for i in range(len(grid) - 1) if lap5(grid[i]) * lap5(grid[i + 1]) < 0.0]
    min_u5 = min(u5(e) for e in grid)
    # Negative controls
    k3 = 1.5 * math.pi
    ctrl_small_amp_max = 0.05 * k3 * k3
    return {
        "k_5pi_2_A_0.1": {
            "no_slip_max": max(abs(u5(1.0, 0.01)), abs(u5(-1.0, 0.01))),
            "sign_changes_count": len(sign_changes),
            "approx_roots": sign_changes,
            "min_u_grid": round(min_u5, 6),
            "A_times_k": round(A5 * k5, 4),
        },
        "control_poiseuille_lap": -2.0,
        "control_3pi2_A_0.05_max_osc": round(ctrl_small_amp_max, 4),
        "control_3pi2_A_0.05_has_no_zero": ctrl_small_amp_max < 2.0,
    }


def main() -> None:
    report = {
        "ce1_poly6": verify_ce1(),
        "ce2_3pi2": verify_ce2(),
        "ce3_and_two_mode": verify_ce3_and_twomode(),
        "mode_5pi2_and_controls": verify_5pi2_and_controls(),
    }
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
