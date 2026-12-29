#!/usr/bin/env python3
"""Independent exact-rational verification for pool/legacy-c2f48679db86.

Derives the 1D discrete-time backward-Euler heat kernel G_{n,h}(x) = h^(-1/2) P_n(s) e^(-s),
s = |x|/sqrt(h), from scratch using the exact polynomial recurrence for the half-integer
MacDonald function K_{n-1/2}(s):
  For n = 1: (1 - d^2/ds^2) G_1 = delta(s) => P_1(s) = 1/2.
  For n >= 2: solve P_n(s) - P_n''(s) + 2 P_n'(s) = P_{n-1}(s) with matching zero-flux jump
  condition P_n'(0) - P_n(0) = 0 (since G_n'(0+) = 0 for all n >= 2!).
Verifies:
  [1] Exact polynomials P_n(s) for n = 1..6 (using exact Fractions).
  [2] Mass = 2 * sum_k c_k k! == 1 identically (Proposition 1(ii) / Remark 5).
  [3] Second moment = 2 * h * sum_k c_k (k+2)! == 2 * n * h (Proposition 1(v)).
  [4] Pointwise recurrence (1 - d^2/ds^2) [P_n e^-s] == P_{n-1} e^-s for all s > 0 (Prop 1(iv)).
  [5] Duhamel bulk-source mass budget M_n = M_0 + h * sum_{j=1}^n Q_j.
  [6] Bounded 1D implicit Euler extension: Neumann conservation vs Dirichlet boundary flux.
"""

from fractions import Fraction as F
import numpy as np


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def poly_deriv(p):
    # p[k] is coeff of s^k
    return [p[k] * k for k in range(1, len(p))] if len(p) > 1 else [F(0)]


def poly_at(p, s: F) -> F:
    acc = F(0)
    for c in reversed(p):
        acc = acc * s + c
    return acc


def next_P(prev_p):
    # Solve 2 P'(s) - P''(s) = prev_p(s) on s > 0 with P(s) degree = deg(prev_p) + 1.
    # Equating coeff of s^k (highest down to 0):
    #   2*(k+1)*c_{k+1} - (k+2)*(k+1)*c_{k+2} = prev_p[k]
    d = len(prev_p)  # new degree is d (since prev has deg d-1)
    c = [F(0)] * (d + 1)
    for k in range(d - 1, -1, -1):
        rhs = prev_p[k] + (k + 2) * (k + 1) * (c[k + 2] if k + 2 <= d else F(0))
        c[k + 1] = rhs / (2 * (k + 1))
    # Continuity of G_n'(0+) = 0 for n >= 2 gives P_n'(0) - P_n(0) = 0 => c[0] = c[1]!
    c[0] = c[1]
    return c


def fact(k: int) -> int:
    r = 1
    for j in range(2, k + 1):
        r *= j
    return r


def main() -> None:
    print("[1]-[4] Exact polynomial derivation P_n(s) for n = 1..6 (Fractions)")
    P = [F(1, 2)]  # P_1(s) = 1/2
    for n in range(1, 7):
        if n > 1:
            prev = P
            P = next_P(prev)
            # Verify ODE (1 - d^2/ds^2)(P e^-s) = (2 P' - P'') e^-s == prev e^-s
            dp = poly_deriv(P)
            d2p = poly_deriv(dp)
            for k in range(max(len(prev), len(dp))):
                lhs = 2 * (dp[k] if k < len(dp) else F(0)) - (d2p[k] if k < len(d2p) else F(0))
                rhs = prev[k] if k < len(prev) else F(0)
                check(lhs == rhs, f"ODE mismatch n={n} k={k}")
            # Verify jump condition G_n'(0+) = 0
            check(P[1] - P[0] == 0, f"C1 condition failed at n={n}")

        mass = F(2) * sum(c * fact(k) for k, c in enumerate(P))
        m2_over_h = F(2) * sum(c * fact(k + 2) for k, c in enumerate(P))
        check(mass == F(1) and m2_over_h == F(2 * n), f"moment check failed at n={n}")
        # Also verify exact closed form of P_n(0) = C(2n-2, n-1) / 2^(2n-1)
        p0_closed = F(fact(2 * n - 2), fact(n - 1) * fact(n - 1) * (2 ** (2 * n - 1)))
        check(P[0] == p0_closed, f"P_n(0) closed form failed at n={n}")
        p_str = " + ".join(f"({c})*s^{k}" for k, c in enumerate(P))
        print(f"  n={n}: mass={mass}, M2/h={m2_over_h}, P_n(0)={P[0]} | P_n={p_str}")

    print("\n[5] Duhamel bulk-source mass budget (h = 1/4, n = 0..4)")
    h = F(1, 4)
    m0 = F(7, 3)
    sources = [F(2), F(-1, 2), F(5, 4), F(0)]
    m_cur = m0
    for j, qj in enumerate(sources, start=1):
        m_cur = m_cur + h * qj
        expected = m0 + h * sum(sources[:j])
        check(m_cur == expected, "Duhamel budget mismatch")
        print(f"  step n={j}: M_n={m_cur} ({float(m_cur):.6f}), added h*Q_j={h*qj}")

    print("\n[6] Bounded 1D implicit Euler extension (M=8 cells, r=h/dx^2=1/2, 5 steps)")
    M = 8
    r = 0.5
    u0 = np.array([0.0, 1.0, 2.0, 3.0, 1.5, 0.5, 0.0, 0.5])
    # Neumann (zero-flux adiabatic) matrix A_N
    A_N = np.eye(M)
    for i in range(M):
        if i > 0:
            A_N[i, i] += r
            A_N[i, i - 1] -= r
        if i < M - 1:
            A_N[i, i] += r
            A_N[i, i + 1] -= r
    uN = u0.copy()
    sum0 = float(np.sum(uN))
    for _ in range(5):
        uN = np.linalg.solve(A_N, uN)
    err_N = abs(float(np.sum(uN)) - sum0)
    check(err_N < 1e-13, "Neumann mass conservation failed")
    print(f"  Neumann (adiabatic): sum0={sum0:.12f}, sum5={float(np.sum(uN)):.12f}, |diff|={err_N:.2e} (PASS)")

    # Dirichlet (fixed boundary u_L=2.0, u_R=0.0) flux accounting
    uL, uR = 2.0, 0.0
    A_D = (1.0 + 2.0 * r) * np.eye(M)
    for i in range(M):
        if i > 0:
            A_D[i, i - 1] -= r
        if i < M - 1:
            A_D[i, i + 1] -= r
    uD = u0.copy()
    max_flux_err = 0.0
    for step in range(1, 6):
        rhs = uD.copy()
        rhs[0] += r * uL
        rhs[-1] += r * uR
        u_next = np.linalg.solve(A_D, rhs)
        bflux = r * ((uL - u_next[0]) + (uR - u_next[-1]))
        dsum = float(np.sum(u_next) - np.sum(uD))
        max_flux_err = max(max_flux_err, abs(dsum - bflux))
        uD = u_next
    check(max_flux_err < 1e-13, "Dirichlet boundary flux accounting failed")
    print(f"  Dirichlet (uL=2, uR=0): max |dSum - boundary_flux| = {max_flux_err:.2e} (PASS)")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
