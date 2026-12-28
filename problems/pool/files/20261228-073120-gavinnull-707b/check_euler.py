# Independent exact check of Berselli & Spirito, Fluids 6(1):42 (2021), Sec. 5.3, Eq. (35).
# Shear mode u = (a sin z, 0, 0) on T^3 = [0, 2*pi]^3: divergence free, (u.grad)u = 0, -Lap u = u.
# Implicit Euler (34) then reduces to a_m = a_{m-1} / (1 + kappa*nu); pressure 0.
# Norms divided by |T^3|/2:  ||u||^2 -> a^2,  ||grad u||^2 -> a^2.
from fractions import Fraction as F
import sympy as sp

# 1) symbolic: one step, both forms of (35)
a0, k, nu = sp.symbols("a0 kappa nu", positive=True)
a1 = a0 / (1 + k * nu)
base = a1**2 - a0**2 + (a1 - a0)**2
print("symbolic corrected residual (2*kappa*nu):", sp.simplify(base + 2 * k * nu * a1**2))
print("symbolic printed residual (kappa*nu):   ", sp.factor(base + k * nu * a1**2))

# 1b) direct check of the 3D claims with sympy: divergence, nonlinear term, -Lap u = u, norms
x, y, z, a = sp.symbols("x y z a")
u = sp.Matrix([a * sp.sin(z), 0, 0]); X = (x, y, z)
print("div u =", sum(sp.diff(u[i], X[i]) for i in range(3)))
print("(u.grad)u =", list(sp.simplify(sum((u[j] * sp.diff(u, X[j]) for j in range(3)), sp.zeros(3, 1)))))
print("-Lap u - u =", list(sp.simplify(-sum((sp.diff(u, v, 2) for v in X), sp.zeros(3, 1)) - u)))
vol = (2 * sp.pi)**3
I = lambda f: sp.integrate(f, (x, 0, 2*sp.pi), (y, 0, 2*sp.pi), (z, 0, 2*sp.pi))
print("||u||^2/(|T3|/2) =", sp.simplify(I(u.dot(u)) / (vol / 2)),
      " ||grad u||^2/(|T3|/2) =", sp.simplify(I(sum(sp.diff(u, v).dot(sp.diff(u, v)) for v in X)) / (vol / 2)))

# 2) exact rationals; parameters: T = 1, nu = 1/10, a = 1 (my choice), n = 4
def run(T, nu, a, n):
    k = F(T) / n
    amp = [F(a)]
    for _ in range(n):
        amp.append(amp[-1] / (1 + k * nu))
    rows = []
    for m in range(1, n + 1):
        b = amp[m]**2 - amp[m-1]**2 + (amp[m] - amp[m-1])**2
        rows.append((m, b + 2 * k * nu * amp[m]**2, b + k * nu * amp[m]**2))
    return k, amp, rows

T, NU, A = 1, F(1, 10), 1
for n in (4,):
    k, amp, rows = run(T, NU, A, n)
    print(f"n={n} kappa={k} kappa*nu={k*NU}")
    for m, rc, rp in rows:
        print(f"  m={m}: corrected={rc}  printed={rp} ({float(rp):.6e})")
    # (36)-(38) and (42) (exact, at t = t_m and right-endpoint limits; v_n piecewise constant)
    E0 = amp[0]**2
    ok36 = all(amp[m]**2 <= E0 for m in range(1, n + 1))
    ok37 = all(k * NU * sum(amp[i]**2 for i in range(1, m + 1)) <= E0 for m in range(1, n + 1))
    ok38 = all(sum((amp[i] - amp[i-1])**2 for i in range(1, m + 1)) <= E0 for m in range(1, n + 1))
    # (42): for t in (t_{m-1}, t_m], ||v_n||^2 + 2 nu int_0^t ||grad v_n||^2 is maximal at t = t_m
    lhs42 = [amp[m]**2 + 2 * NU * k * sum(amp[i]**2 for i in range(1, m + 1)) for m in range(1, n + 1)]
    # what (42) would give if derived from the printed (35) instead: sum of printed identity is
    # ||u^m||^2 + sum diff^2 + kappa*nu*sum ||grad||^2 = E0 + (sum of printed residuals) -> only nu, not 2 nu
    print("  (36),(37),(38) hold:", ok36, ok37, ok38)
    print("  (42) lhs at t_m:", [str(v) for v in lhs42], "<= E0:", all(v <= E0 for v in lhs42))
    print("  energy split at t_n: E0 - ||u^n||^2 =", E0 - amp[n]**2,
          "= viscous", 2 * k * NU * sum(amp[i]**2 for i in range(1, n + 1)),
          "+ numerical", sum((amp[i] - amp[i-1])**2 for i in range(1, n + 1)))

# 3) numerical dissipation vs kappa (T = 1, nu = 1/10, a = 1)
prev = None
for n in (4, 8, 16, 32, 64, 128):
    k, amp, _ = run(T, NU, A, n)
    nd = sum((amp[i] - amp[i-1])**2 for i in range(1, n + 1))
    print(f"n={n:4d} numerical dissipation={float(nd):.6e}" + (f" ratio prev/this={float(prev/nd):.4f}" if prev else ""))
    prev = nd

# 4) which (kappa*nu, a) give printed residual -40/1681 at m = 1?
s = sp.symbols("s", positive=True)
print("kappa*nu solving s/(1+s)^2 = 40/1681 (a=1):", sp.solve(sp.Eq(s / (1 + s)**2, sp.Rational(40, 1681)), s))
