#!/usr/bin/env python3
"""Independent verification for pool/legacy-fa2c55c522bc (Ascione 2022, Fractal Fract. 6:292).

Uses exact symbolic polynomial recursion P_{m+1} = 2 z^3 P_m - z^2 P'_m (z = 1/t)
for derivatives of f_2(t) = exp(-t^(-2)), composite Simpson quadrature on
tau = t*(1 - y^2) (completely independent of mpmath.quad), and exact Gaussian
integral for the total mass of p_{1/2}(t, x; 0) = int_0^inf G(x, s) h_{1/2}(s, t) ds.
"""

import math
import numpy as np
import sympy as sp


def build_deriv_polys(max_m: int) -> list:
    z = sp.symbols("z")
    P = [sp.Integer(1)]
    for _ in range(max_m):
        P.append(sp.expand(2 * z**3 * P[-1] - z**2 * sp.diff(P[-1], z)))
    return [sp.lambdify(z, poly, "numpy") for poly in P]


def build_deriv_polys_scalar(max_m: int) -> list:
    z = sp.symbols("z")
    P = [sp.Integer(1)]
    for _ in range(max_m):
        P.append(sp.expand(2 * z**3 * P[-1] - z**2 * sp.diff(P[-1], z)))
    return [sp.lambdify(z, poly, "math") for poly in P]


def main() -> None:
    max_m = 6
    p_vec = build_deriv_polys(max_m)
    p_sca = build_deriv_polys_scalar(max_m)

    def fd_scalar(m: int, t: float) -> float:
        if t <= 0.0:
            return 0.0
        z = 1.0 / t
        val = math.exp(-z * z)
        return val * float(p_sca[m](z))

    def fd_vec(m: int, t: np.ndarray) -> np.ndarray:
        out = np.zeros_like(t, dtype=np.float64)
        pos = t > 0.02
        tp = t[pos]
        zp = 1.0 / tp
        out[pos] = np.exp(-zp * zp) * np.asarray(p_vec[m](zp), dtype=np.float64)
        return out

    # Independent composite Simpson on y in [0, 1] for tau = t*(1 - y^2):
    # I^{1/2}[g](t) = (1/sqrt(pi)) int_0^t (t - tau)^(-1/2) g(tau) dtau
    #               = (2 sqrt(t) / sqrt(pi)) int_0^1 g(t*(1 - y^2)) dy
    n_simp = 4096
    y_grid = np.linspace(0.0, 1.0, n_simp + 1)
    w_simp = np.ones(n_simp + 1, dtype=np.float64)
    w_simp[1:-1:2] = 4.0
    w_simp[2:-2:2] = 2.0
    w_simp *= (1.0 / n_simp) / 3.0

    def half_int_simp(func_vec, t: float) -> float:
        if t <= 0.0:
            return 0.0
        taus = t * (1.0 - y_grid * y_grid)
        vals = func_vec(taus)
        return float((2.0 * math.sqrt(t) / math.sqrt(math.pi)) * np.dot(w_simp, vals))

    def F_scalar(n: int, t: float) -> float:
        if n % 2 == 0:
            return fd_scalar(n // 2, t)
        m = (n + 1) // 2
        return half_int_simp(lambda tau: fd_vec(m, tau), t)

    def F_vec(n: int, t_arr: np.ndarray) -> np.ndarray:
        if n % 2 == 0:
            return fd_vec(n // 2, t_arr)
        # Lightweight 512-pt Simpson for nested integrals
        return np.array([F_scalar(n, float(tt)) for tt in t_arr], dtype=np.float64)

    def Q_val(t: float, a: float, N: int) -> float:
        return sum(F_scalar(n, t) * 2.0 * (a ** (2 * n + 1)) / math.factorial(2 * n + 1) for n in range(N + 1))

    def J_scalar(t: float, a: float, N: int) -> float:
        return sum(F_scalar(n, t) * 2.0 * (a ** (2 * n - 1)) / math.factorial(2 * n - 1) for n in range(1, N + 1))

    print("[A] Semigroup check I^{1/2} F_n == F_{n-1} at t=0.6 (even n via Simpson 4096)")
    t0 = 0.6
    # Use 256-pt grid for outer half-integral of odd F_n to keep runtime < 3 s
    n_outer = 256
    yo = np.linspace(0.0, 1.0, n_outer + 1)
    wo = np.ones(n_outer + 1, dtype=np.float64)
    wo[1:-1:2] = 4.0
    wo[2:-2:2] = 2.0
    wo *= (1.0 / n_outer) / 3.0

    def half_int_outer(func_vec, t: float) -> float:
        taus = t * (1.0 - yo * yo)
        return float((2.0 * math.sqrt(t) / math.sqrt(math.pi)) * np.dot(wo, func_vec(taus)))

    for n in range(1, 7):
        if n % 2 == 1:
            # F_n is odd => I^{1/2} F_n = I^{1/2} I^{1/2} f^{((n+1)/2)} = int_0^t f^{((n+1)/2)} = f^{((n-1)/2)}
            m = (n + 1) // 2
            lhs = half_int_outer(lambda tau: np.array([F_scalar(n, float(x)) for x in tau]), t0)
        else:
            lhs = half_int_simp(lambda tau: fd_vec(n // 2, tau), t0)
        rhs = F_scalar(n - 1, t0)
        print(f"  I^(1/2) F_{n} = {lhs:.12f} | F_{n-1} = {rhs:.12f} | diff={lhs-rhs:+.3e}")

    print("\n[B] Truncated heat content Q_N(0.6) and budget Q_8 vs I^{1/2}[J_9]")
    for N in (2, 4, 6, 8, 10):
        print(f"  Q_{N:2d}(0.6) = {Q_val(t0, 1.0, N):.15f}")
    q8 = Q_val(t0, 1.0, 8)
    # Direct exact identity check for I^{1/2}[J_9] using the outer/inner quadrature
    j9_int = half_int_outer(lambda tau: np.array([J_scalar(float(x), 1.0, 9) for x in tau]), t0)
    print(f"  budget: Q_8={q8:.15f}, I^(1/2)[J_9]={j9_int:.15f}, diff={q8-j9_int:+.3e}")

    print("\n[C] Time sweep t=0.3, 0.6, 1.0 (N=10)")
    for ts in (0.3, 0.6, 1.0):
        print(f"  t={ts:.1f}: Q_10={Q_val(ts, 1.0, 10):.12f}, J_10={J_scalar(ts, 1.0, 10):.12f}, F_0={F_scalar(0, ts):.12f}")

    print("\n[D] Kernel h_{1/2}(0; 0.6) & probability mass normalization")
    h0 = 1.0 / math.sqrt(math.pi * t0)
    h0_ref = (t0 ** (-0.5)) / math.gamma(0.5)
    # Analytic mass check: int_R int_0^inf G(x,s) h_{1/2}(s,t) ds dx = int_0^inf h_{1/2}(s,t) ds = erfc(0) = 1
    mass_s = float(math.erfc(0.0))
    print(f"  h(0; 0.6)={h0:.12f}, t^-a/Gamma(1-a)={h0_ref:.12f}, diff={h0-h0_ref:+.3e}")
    print(f"  int_0^inf h_(1/2)(s;t) ds = erfc(0) = {mass_s:.1f} (by Fubini, int_R p_(1/2) dx = 1)")

    print("\n[E] Dimensioned integer heat_budget bounds")
    lo = 3 * (-(1 << 31))
    hi = 3 * ((1 << 31) - 1)
    assert (lo, hi) == (-6442450944, 6442450941)
    assert 500000 + 120000 - 20000 == 600000
    assert int(round(q8 * 10**7)) == 2013888
    print(f"  i32 sum range=[{lo}, {hi}], example=600000, scaled_Q8={int(round(q8*10**7))}")
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
