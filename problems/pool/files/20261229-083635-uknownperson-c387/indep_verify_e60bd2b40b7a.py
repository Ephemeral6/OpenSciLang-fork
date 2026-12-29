#!/usr/bin/env python3
"""Independent verification for pool/legacy-e60bd2b40b7a (Fluids 6(1):42 implicit Euler energy).

Checks:
  [A] Exact SymPy polarization identity & shear-mode implicit Euler step across n=1..64
      using Fraction, including exact n=4,m=1 residual (-40/1681 vs 0), exact energy split,
      exact integral for Eq. (41) factor kappa/3, and Eq. (42) inequality at fractional times.
  [B] Generic 3D divergence-free vector field on T^3 (N=16 FFT spectral grid, <1 MB RAM)
      verifying nonlinear advection work and pressure work vanish while ||(u.grad)u||^2 > 0.
  [C] Out-of-domain plane Couette exact Fraction balance (visc = bwork = 12).
"""

from fractions import Fraction
import math
import numpy as np
import sympy as sp


def part_a() -> None:
    print("[A] Polarization identity & exact periodic shear mode u = (a sin(kz), 0, 0)")
    a_sym, b_sym, kap_s, nu_s, G_s = sp.symbols("a b kappa nu G")
    # 2*(a-b)*a - (a^2 - b^2 + (a-b)^2)
    pol_err = sp.simplify(2 * (a_sym - b_sym) * a_sym - (a_sym**2 - b_sym**2 + (a_sym - b_sym)**2))
    assert pol_err == 0
    # Independent integral for Eq. (41): int_0^1 (1-s)^2 ds = 1/3
    s_sym = sp.symbols("s")
    c41 = sp.integrate((1 - s_sym) ** 2, (s_sym, 0, 1))
    assert c41 == sp.Rational(1, 3)
    print(f"  SymPy polarization residual={pol_err}, int_0^1 (1-s)^2 ds={c41}")

    nu, k, T, a0 = Fraction(1, 10), 1, Fraction(1), Fraction(1)
    for n in (1, 2, 4, 8, 16, 32, 64):
        kap = T / n
        factor = Fraction(1, 1) / (1 + kap * nu * k * k)
        amp = [a0]
        for _ in range(n):
            amp.append(amp[-1] * factor)
        E = [x * x for x in amp]
        G = [k * k * x * x for x in amp]
        res_corr = [E[m] - E[m - 1] + (amp[m] - amp[m - 1]) ** 2 + 2 * kap * nu * G[m] for m in range(1, n + 1)]
        res_print = [E[m] - E[m - 1] + (amp[m] - amp[m - 1]) ** 2 + kap * nu * G[m] for m in range(1, n + 1)]
        visc = sum(2 * kap * nu * G[m] for m in range(1, n + 1))
        numd = sum((amp[m] - amp[m - 1]) ** 2 for m in range(1, n + 1))
        assert all(r == 0 for r in res_corr)
        assert E[0] - E[-1] == visc + numd

        cum = Fraction(0)
        ok42 = True
        min_slack = None
        for m in range(1, n + 1):
            for s in (Fraction(1, 3), Fraction(1, 2), Fraction(1)):
                sl = E[0] - (E[m] + 2 * nu * (cum + s * kap * G[m]))
                if sl < 0:
                    ok42 = False
                if min_slack is None or sl < min_slack:
                    min_slack = sl
            cum += kap * G[m]
        assert ok42
        # Check exact (41) integral sum
        i41 = sum(kap * (amp[m - 1] - amp[m]) ** 2 * Fraction(1, 3) for m in range(1, n + 1))
        assert i41 == (kap / 3) * numd
        e_cont = math.exp(-2.0 * float(nu) * k * k * float(T))
        print(
            f"  n={n:2d} kap={str(kap):>4}: corr=0, min_pr={float(min(res_print)):+.6e}, "
            f"dE={float(E[0]-E[-1]):.10f}, visc={float(visc):.10f}, num={float(numd):.3e}, "
            f"slack42={float(min_slack):.3e}, En={float(E[-1]):.10f} (cont={e_cont:.10f})"
        )

    # Exact n=4, m=1 breakdown
    kap = Fraction(1, 4)
    a1 = Fraction(1, 1) / (1 + kap * nu)
    lhs_pr = a1**2 - 1 + (a1 - 1) ** 2 + kap * nu * a1**2
    lhs_co = a1**2 - 1 + (a1 - 1) ** 2 + 2 * kap * nu * a1**2
    pr_implied = 1 - a1**2 - (a1 - 1) ** 2
    true_term = kap * nu * a1**2
    assert (a1, lhs_pr, lhs_co, pr_implied, true_term) == (
        Fraction(40, 41),
        Fraction(-40, 1681),
        Fraction(0),
        Fraction(80, 1681),
        Fraction(40, 1681),
    )
    print(f"  exact n=4,m=1: a1={a1}, printed={lhs_pr}, corrected={lhs_co}, implied={pr_implied}, true={true_term}")


def part_b() -> None:
    print("\n[B] 3D divergence-free spectral test on T^3 (N=16)")
    N = 16
    x = 2.0 * np.pi * np.arange(N) / N
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    # Independent divergence-free vector potential (different modes from original)
    A1 = np.sin(Y) * np.cos(2 * Z) + 0.5 * np.cos(X + Z)
    A2 = np.cos(X) * np.sin(Z) + 0.3 * np.sin(2 * X - Y)
    A3 = np.sin(X + Y) + 0.7 * np.cos(Y) * np.cos(Z)
    kk = np.fft.fftfreq(N, d=1.0 / N)
    KX, KY, KZ = np.meshgrid(kk, kk, kk, indexing="ij")

    def deriv(f: np.ndarray, K: np.ndarray) -> np.ndarray:
        return np.real(np.fft.ifftn(1j * K * np.fft.fftn(f)))

    u1 = deriv(A3, KY) - deriv(A2, KZ)
    u2 = deriv(A1, KZ) - deriv(A3, KX)
    u3 = deriv(A2, KX) - deriv(A1, KY)
    div_max = float(np.max(np.abs(deriv(u1, KX) + deriv(u2, KY) + deriv(u3, KZ))))
    adv1 = u1 * deriv(u1, KX) + u2 * deriv(u1, KY) + u3 * deriv(u1, KZ)
    adv2 = u1 * deriv(u2, KX) + u2 * deriv(u2, KY) + u3 * deriv(u2, KZ)
    adv3 = u1 * deriv(u3, KX) + u2 * deriv(u3, KY) + u3 * deriv(u3, KZ)
    p = np.sin(X) * np.cos(Y + Z) + np.cos(2 * Z)
    vol = (2.0 * np.pi) ** 3
    w_adv = float(np.mean(adv1 * u1 + adv2 * u2 + adv3 * u3)) * vol
    w_prs = float(np.mean(deriv(p, KX) * u1 + deriv(p, KY) * u2 + deriv(p, KZ) * u3)) * vol
    n_sq = float(np.mean(adv1**2 + adv2**2 + adv3**2)) * vol
    u_sq = float(np.mean(u1**2 + u2**2 + u3**2)) * vol
    assert div_max < 1e-13 and abs(w_adv) < 1e-12 and abs(w_prs) < 1e-12 and n_sq > 100
    print(f"  max|div u|={div_max:.3e}, int(u.grad u).u={w_adv:.3e}, int(grad p).u={w_prs:.3e}")
    print(f"  int|(u.grad)u|^2={n_sq:.6f}, ratio={abs(w_adv)/n_sq:.3e}, int|u|^2={u_sq:.6f}")


def part_c() -> None:
    print("\n[C] Out-of-domain plane Couette exact balance (E = 1/2 ||u||^2)")
    U, h, Lx, Lz, nu = Fraction(2), Fraction(1, 2), Fraction(3), Fraction(5), Fraction(1, 10)
    vol = Lx * Lz * h
    visc = nu * (U / h) ** 2 * vol
    bwork = nu * (U / h) * U * Lx * Lz
    assert visc == bwork == Fraction(12)
    print(f"  visc={visc}, boundary_work={bwork}, dE/dt=0 == -visc+bwork: {0 == -visc + bwork}")


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    print("\nALL ASSERTIONS PASSED.")
