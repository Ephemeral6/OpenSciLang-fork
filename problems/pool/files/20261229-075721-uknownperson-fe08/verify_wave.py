"""Independent verification of pool/legacy-20c01e9c2f1d (Gao 2022 CFL & Eq. 24)."""
from fractions import Fraction
import math
import sympy as sp


def main():
    print("=== A. Symbolic Eq.(13)/(14)/(16) identities ===")
    t, tau, P, Q, L, K, a = sp.symbols("t tau P Q L K a", positive=True)
    d0 = 2 * P + Q * t + L * (1 + P) * (1 + K) * t**2 / 2
    rhs16 = sp.simplify((1 + K) * L / (2 * a) * sp.integrate(2 * a * (tau - t) * d0, (t, 0, tau)))
    eq14_n1 = (
        2 * L * (1 + K) * P * tau**2 / sp.factorial(2)
        + L * (1 + K) * Q * tau**3 / sp.factorial(3)
        + L**2 * (1 + K)**2 * (1 + P) * tau**4 / sp.factorial(4)
    )
    eq14_n0 = 2 * P + Q * tau + L * (1 + K) * (1 + P) * tau**2 / 2
    print("  eq16 - eq14(n=1) =", sp.simplify(rhs16 - eq14_n1))
    print("  eq14(n=0) - eq13 =", sp.simplify(eq14_n0 - d0.subs(t, tau)))

    print("\n=== B. Eq.(14) infinite series closed form ===")
    s = sp.Symbol("s", positive=True)
    n = sp.Symbol("n", integer=True, nonnegative=True)
    c = s**2
    ser = sp.Sum(
        2 * P * c**n * tau**(2 * n) / sp.factorial(2 * n)
        + Q * c**n * tau**(2 * n + 1) / sp.factorial(2 * n + 1)
        + (1 + P) * c**(n + 1) * tau**(2 * n + 2) / sp.factorial(2 * n + 2),
        (n, 0, sp.oo),
    )
    closed = 2 * P * sp.cosh(s * tau) + Q * sp.sinh(s * tau) / s + (1 + P) * (sp.cosh(s * tau) - 1)
    subs = {P: 1, Q: 1, tau: 10, s: sp.Rational(1, 3)}
    print("  series(P=1,Q=1,tau=10,s=1/3) =", sp.N(ser.subs(subs), 15))
    print("  closed(P=1,Q=1,tau=10,s=1/3) =", sp.N(closed.subs(subs), 15))
    print("  limit s->0 of closed         =", sp.limit(closed, s, 0))

    print("\n=== C. Counterexample to Eq.(24) RHS ===")
    def eq24_rhs(Pv, Qv, Lv, Kv, tv):
        return (1 + 2 * Pv + Qv) * math.exp(math.sqrt(Lv * (1 + Kv)) * tv)
    # Exact d'Alembert solution for g=h=0, psi=0, phi=1 is X(tau, y) = tau
    tau_v = 10.0
    for Kg in (0.0, 1.0, 100.0):
        Lv = 1e-8 / (1 + Kg)
        rhs = eq24_rhs(1.0, 1.0, Lv, Kg, tau_v)
        print(f"  K_g={Kg:5.1f}, L={Lv:.3e}: |X|={tau_v:.6f}, rhs={rhs:.6f}, violated={tau_v > rhs}")
    rhs_fixed = eq24_rhs(1.0, 1.0, 1e-8, 100.0, tau_v)
    print(f"  Fixed L=1e-8, K_g=100: |X|={tau_v:.6f}, rhs={rhs_fixed:.6f}, violated={tau_v > rhs_fixed}")

    print("\n=== D. Example 2 non-vacuity (P=1, Q=1, g=0, h=1) ===")
    for Lv in (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(2)):
        ok8 = all(0 <= Lv * abs(Fraction(x) - Fraction(v)) for x in range(-5, 6) for v in range(-5, 6))
        ok9 = all(1 <= Lv * (1 + abs(Fraction(x, 3))) for x in range(-30, 31))
        print(f"  L={str(Lv):>3s}: eq8={ok8}, eq9_grid={ok9}")

    print("\n=== E. Positive CFL predicate ===")
    cfl = lambda av, dt, dy: av > 0 and dt > 0 and dy > 0 and av * dt <= dy
    print(" ", [(t3, cfl(*t3)) for t3 in ((1, 1, 1), (1, 1, 2), (2, 1, 1), (255, 255, 65025), (0, 1, 0))])

    print("\n=== F. Leapfrog dispersion & forcing decoupling (a=1, k=1, T0=2.5) ===")
    def leapfrog(N, r, a_v, T_target, forcing):
        dy = 2.0 * math.pi / N
        dt = r * dy / a_v
        steps = int(round(T_target / dt))
        T = steps * dt
        rr = (a_v * dt / dy) ** 2
        y = [j * dy for j in range(N)]
        u0 = [math.sin(v) for v in y]
        lap = lambda u: [u[(j + 1) % N] - 2.0 * u[j] + u[(j - 1) % N] for j in range(N)]
        l0 = lap(u0)
        u1 = [u0[j] + 0.5 * rr * l0[j] + 0.5 * dt * dt * forcing(0.0) for j in range(N)]
        for m in range(1, steps):
            lm = lap(u1)
            f = forcing(m * dt)
            u2 = [2.0 * u1[j] - u0[j] + rr * lm[j] + dt * dt * f for j in range(N)]
            u0, u1 = u1, u2
        A = (2.0 / N) * sum(u1[j] * math.sin(y[j]) for j in range(N))
        B0 = sum(u1) / N
        return A, B0, dt, dy, T

    cdot = lambda tt: math.cos(3.0 * tt)
    zero = lambda tt: 0.0
    for r in (0.5, 0.9, 1.0):
        errs = []
        for N in (32, 64):
            A, B0, dt, dy, T = leapfrog(N, r, 1.0, 2.5, cdot)
            A0 = leapfrog(N, r, 1.0, 2.5, zero)[0]
            wh = math.acos(max(-1.0, min(1.0, A))) / T
            # Independent exact dispersion formula: N * asin(r * sin(pi/N)) / (pi * r) - 1
            err_disp = N * math.asin(r * math.sin(math.pi / N)) / (math.pi * r) - 1.0
            errs.append(wh - 1.0)
            print(f"  r={r:.1f} N={N}: omega_err={wh-1.0:+.5e} disp_exact={err_disp:+.5e} "
                  f"diff_forcing={abs(A-A0):.2e} k0={B0:.6f} exact_k0={(1-math.cos(3*T))/9:.6f}")
        ratio = errs[0] / errs[1] if abs(errs[1]) > 1e-12 else float("nan")
        print(f"    N32/N64 error ratio = {ratio:.4f}")

    print("\n=== G. CFL violation (r=1.05, N=64, T=40) ===")
    A_bad, _, _, _, T_bad = leapfrog(64, 1.05, 1.0, 40.0, zero)
    print(f"  r=1.05 N=64 T={T_bad:.4f}: |A_k1|={abs(A_bad):.3e}")


if __name__ == "__main__":
    main()
