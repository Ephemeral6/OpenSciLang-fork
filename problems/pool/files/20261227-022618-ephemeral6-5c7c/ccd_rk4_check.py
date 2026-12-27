"""Independent re-check of legacy-046f9274568e (Gurarslan 2021, Mathematics 9, 1027).

Written from scratch; does not import or run the original record's code.
All arithmetic is exact (sympy / fractions) unless labelled "float".
"""
from fractions import Fraction as F
import sympy as sp

x, h = sp.symbols("x h", positive=True)

# ---------------------------------------------------------------- 1. Taylor-matched CCD coefficients
al, be, c1, ga, de, c2 = sp.symbols("al be c1 ga de c2")


def eq1(f, sgn_d2=-1, sgn_rhs=-1):
    """al(f'_+ + f'_-) + f'_0 + be*h*(f''_+ + sgn_d2 f''_-) - c1/h (f_+ + sgn_rhs f_-) at x=0."""
    d1, d2 = sp.diff(f, x), sp.diff(f, x, 2)
    at = lambda g, s: g.subs(x, s * h)
    return sp.simplify(al * (at(d1, 1) + at(d1, -1)) + at(d1, 0)
                       + be * h * (at(d2, 1) + sgn_d2 * at(d2, -1))
                       - c1 / h * (at(f, 1) + sgn_rhs * at(f, -1)))


def eq2(f):
    d1, d2 = sp.diff(f, x), sp.diff(f, x, 2)
    at = lambda g, s: g.subs(x, s * h)
    return sp.simplify(ga / h * (at(d1, 1) - at(d1, -1)) + de * (at(d2, 1) + at(d2, -1)) + at(d2, 0)
                       - c2 / h**2 * (at(f, 1) - 2 * at(f, 0) + at(f, -1)))


sol1 = sp.solve([eq1(x**k) for k in (1, 3, 5)], [al, be, c1], dict=True)[0]
sol2 = sp.solve([eq2(x**k) for k in (2, 4, 6)], [ga, de, c2], dict=True)[0]
print("Taylor-matched eq(6) coefficients:", sol1)
print("Taylor-matched eq(7) coefficients:", sol2)
assert sol1 == {al: sp.Rational(7, 16), be: sp.Rational(-1, 16), c1: sp.Rational(15, 16)}
assert sol2 == {ga: sp.Rational(9, 8), de: sp.Rational(-1, 8), c2: 3}
# Corrected (difference) form is exact for 1..x^6 (even powers vanish by symmetry).
for k in range(0, 7):
    assert sp.simplify(eq1(x**k).subs(sol1)) == 0 and sp.simplify(eq2(x**k).subs(sol2)) == 0
first_fail1 = next(k for k in range(7, 12) if sp.simplify(eq1(x**k).subs(sol1)) != 0)
first_fail2 = next(k for k in range(7, 12) if sp.simplify(eq2(x**k).subs(sol2)) != 0)
print("first monomial violating eq(6)/eq(7):", first_fail1, first_fail2)

# Printed signs of eq(6): f''_+ + f''_-, and f_+ + f_- on the right (negative control N1).
r_const = sp.simplify(eq1(sp.Integer(1) + 0 * x, sgn_d2=+1, sgn_rhs=+1).subs(sol1))
r_x2_rhsfixed = sp.simplify(eq1(x**2, sgn_d2=+1, sgn_rhs=-1).subs(sol1))
r_x2_both = sp.simplify(eq1(x**2, sgn_d2=+1, sgn_rhs=+1).subs(sol1))
print("printed eq(6): f=1 ->", r_const, "; f=x^2 with RHS fixed ->", r_x2_rhsfixed,
      "; f=x^2 as printed ->", r_x2_both)
assert r_const == -sp.Rational(15, 8) / h
assert r_x2_rhsfixed == -h / 4

# ---------------------------------------------------------------- 2. 4-node periodic system
N = 4


def solve(M, rhs):
    n = len(M)
    A = [[F(v) for v in row] + [F(r)] for row, r in zip(M, rhs)]
    for col in range(n):
        piv = next(i for i in range(col, n) if A[i][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [v / p for v in A[col]]
        for i in range(n):
            if i != col and A[i][col] != 0:
                q = A[i][col]
                A[i] = [a - q * b for a, b in zip(A[i], A[col])]
    return [A[i][-1] for i in range(n)]


def ccd_d2(U, coef=(F(7, 16), F(-1, 16), F(15, 16), F(9, 8), F(-1, 8), F(3))):
    """Return b_j = h^2 f''_j for periodic samples U (h=1). Unknowns: a_0..a_3 (=h f'), b_0..b_3."""
    A1, B1, C1, G2, D2, C2 = coef
    M, rhs = [], []
    for j in range(N):
        l, r = (j - 1) % N, (j + 1) % N
        row = [F(0)] * (2 * N)
        row[l] += A1; row[r] += A1; row[j] += 1
        row[N + r] += B1; row[N + l] -= B1
        M.append(row); rhs.append(C1 * (U[r] - U[l]))
    for j in range(N):
        l, r = (j - 1) % N, (j + 1) % N
        row = [F(0)] * (2 * N)
        row[r] += G2; row[l] -= G2
        row[N + r] += D2; row[N + l] += D2; row[N + j] += 1
        M.append(row); rhs.append(C2 * (U[r] - 2 * U[j] + U[l]))
    return solve(M, rhs)[N:]


cols = [ccd_d2([1 if i == k else 0 for i in range(N)]) for k in range(N)]
L = [[cols[k][j] for k in range(N)] for j in range(N)]  # L[j][k]: influence of U_k on b_j
row0 = [L[0][k] * 230 for k in range(N)]
print("230 * row 0 of h^2 D_xx (self, right, opposite, left):", row0)
assert row0 == [-837, 552, -267, 552]
assert all(sum(r) == 0 for r in L)          # constants -> zero
assert all(sum(L[j][k] for j in range(N)) == 0 for k in range(N))  # column sums: conservation

# Fourier symbol, analytic for general theta, evaluated on the 4-node modes
th = sp.symbols("theta", real=True)
Aa, Bb = sp.symbols("Aa Bb")
s, cth = sp.sin(th), sp.cos(th)
symb = sp.solve([Aa * (16 + 14 * cth) - 2 * sp.I * s * Bb - 30 * sp.I * s,
                 18 * sp.I * s * Aa + Bb * (8 - 2 * cth) - 48 * (cth - 1)], [Aa, Bb], dict=True)[0][Bb]
symb = sp.simplify(symb)
print("symbol of h^2 D_xx:", symb)
eig = [sp.nsimplify(sp.simplify(symb.subs(th, 2 * sp.pi * m / N))) for m in range(N)]
print("eigenvalues on 4-node ring:", eig)
assert eig == [0, sp.Rational(-57, 23), sp.Rational(-48, 5), sp.Rational(-57, 23)]
# exact theta^2 symbol for comparison at theta = pi: -pi^2 ~ -9.8696
print("float: exact -theta^2 at pi =", float(-sp.pi**2), "CCD =", float(eig[2]))

# ---------------------------------------------------------------- 3. RK4 with mu = 1/20
def R(z):
    return 1 + z + z**2 / 2 + z**3 / 6 + z**4 / 24


def matvec(M, v):
    return [sum(M[j][k] * v[k] for k in range(N)) for j in range(N)]


def rk4_step(v, mu, Lm=L):
    f = lambda u: [mu * q for q in matvec(Lm, u)]
    k1 = f(v)
    k2 = f([a + b / 2 for a, b in zip(v, k1)])
    k3 = f([a + b / 2 for a, b in zip(v, k2)])
    k4 = f([a + b for a, b in zip(v, k3)])
    return [a + (p + 2 * q + 2 * r + t) / 6 for a, p, q, r, t in zip(v, k1, k2, k3, k4)]


mu = F(1, 20)
amp = [R(F(int(sp.numer(e)), int(sp.denom(e))) * mu) for e in eig]
print("RK4 amplification per mode:", amp, [float(a) for a in amp])
assert amp[0] == 1 and all(0 < a <= 1 for a in amp)
imp = [F(1), F(0), F(0), F(0)]
out = rk4_step(imp, mu)
print("impulse after one RK4 step:", out, [float(v) for v in out])
assert sum(out) == 1
assert min(out) == out[2] == F(-16559194554699, 447745600000000)
# Independent route: modal synthesis U_j = (1/4) sum_m amp_m e^{2 pi i m j/4}
cos_half_pi = [1, 0, -1, 0]  # cos(pi j / 2), j = 0..3
modal = [(amp[0] + 2 * amp[1] * cos_half_pi[j] + amp[2] * (-1) ** j) / 4 for j in range(N)]
assert modal == out
const = rk4_step([F(5)] * 4, mu)
assert const == [F(5)] * 4

# ---------------------------------------------------------------- 4. negative controls
# N2: perturb one coefficient 552 -> 553 in row 0
Lbad = [row[:] for row in L]
Lbad[0][1] = F(553, 230)
bad_const = rk4_step([F(1)] * 4, mu, Lbad)
bad_imp = rk4_step(imp, mu, Lbad)
print("N2 perturbed: constant ->", [float(v) for v in bad_const], "impulse sum", float(sum(bad_imp)))
assert bad_const != [F(1)] * 4 or sum(bad_imp) != 1
# N3: larger mu breaks the no-amplification check
mu3 = F(3, 10)
amp3 = [R(F(int(sp.numer(e)), int(sp.denom(e))) * mu3) for e in eig]
print("N3 mu=3/10 amplifications:", [float(a) for a in amp3])
assert max(abs(a) for a in amp3) > 1
# stability limit on the most negative CCD mode: |R(z)| = 1 at z ~ -2.7853 (float)
zstar = sp.nsolve(sp.Symbol("z")**4 / 24 + sp.Symbol("z")**3 / 6 + sp.Symbol("z")**2 / 2 + sp.Symbol("z"), sp.Symbol("z"), -2.8)
print("float: RK4 real-axis limit z* =", float(zstar), "-> mu_max on 4-node ring =", float(zstar / (-sp.Rational(48, 5))))
# N4: second-order central difference, eigenvalues 0,-2,-4,-2
L2 = [[F(-2) if j == k else F(1) if (j - k) % 4 in (1, 3) else F(0) for k in range(N)] for j in range(N)]
out2 = rk4_step(imp, mu, L2)
print("N4 second-order FD impulse:", out2, [float(v) for v in out2])
assert min(out2) >= 0 and sum(out2) == 1

# ---------------------------------------------------------------- 5. where does the negative value come from?
# Exact semi-discrete flow exp(mu*lambda) per mode (float, reported only)
ex = [sp.exp(e * sp.Rational(1, 20)) for e in eig]
opp = sp.N((ex[0] - 2 * ex[1] + ex[2]) / 4, 15)
print("float: exact semi-discrete flow, opposite node =", opp)
# Continuous heat equation on a ring of length 4 with a node-sampled impulse has no
# unique continuum analogue; instead report the CCD flow sign for a range of mu.
for m in (F(1, 100), F(1, 20), F(1, 5), F(1, 2)):
    exm = [sp.exp(e * m) for e in eig]
    print("  mu =", m, "exact-flow opposite node (float):", float((exm[0] - 2 * exm[1] + exm[2]) / 4),
          "RK4 opposite node (float):",
          float((R(F(0)) - 2 * R(F(-57, 23) * m) + R(F(-48, 5) * m)) / 4))
print("ALL CHECKS PASSED")
