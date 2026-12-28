"""Independent sympy check of D2Q9 shallow-water equilibrium moments.

Equilibrium: Zhou (2022), Water 14, 2065, Eq. (8), with lambda_alpha = 1 for
alpha = 1,3,5,7 and 1/4 for alpha = 2,4,6,8.  Assumed geometry (not stated in
the paper's text): odd alpha = axis directions, even alpha = diagonals.
"""
import sympy as sp

h, g, e = sp.symbols("h g e", positive=True)
ux, uy = sp.symbols("u_x u_y", real=True)

# alpha = 1..8, counter-clockwise from +x; odd = axis, even = diagonal
E_AXIS_ODD = [(0, 0), (1, 0), (1, 1), (0, 1), (-1, 1),
              (-1, 0), (-1, -1), (0, -1), (1, -1)]
LAM = [None, 1, sp.Rational(1, 4), 1, sp.Rational(1, 4),
       1, sp.Rational(1, 4), 1, sp.Rational(1, 4)]


def feq(u, vel, lam, coef=(sp.Rational(5, 6), sp.Rational(1, 6))):
    c0, c1 = coef
    uu = u[0] ** 2 + u[1] ** 2
    out = [h * (1 - c0 * g * h / e**2 - sp.Rational(2, 3) * uu / e**2)]
    for a in range(1, 9):
        ex, ey = vel[a][0] * e, vel[a][1] * e
        eu = ex * u[0] + ey * u[1]
        out.append(lam[a] * h * (c1 * g * h / e**2 + eu / (3 * e**2)
                                 + eu**2 / (2 * e**4) - uu / (6 * e**2)))
    return out


def moments(f, vel):
    M0 = sp.simplify(sum(f))
    M1 = [sp.simplify(sum(f[a] * vel[a][i] * e for a in range(9))) for i in range(2)]
    M2 = [[sp.simplify(sum(f[a] * vel[a][i] * vel[a][j] * e**2 for a in range(9)))
           for j in range(2)] for i in range(2)]
    return M0, M1, M2


def report(tag, f, vel, u):
    M0, M1, M2 = moments(f, vel)
    target2 = [[sp.Rational(1, 2) * g * h**2 * int(i == j) + h * u[i] * u[j]
                for j in range(2)] for i in range(2)]
    r0 = sp.simplify(M0 - h)
    r1 = [sp.simplify(M1[i] - h * u[i]) for i in range(2)]
    r2 = [[sp.simplify(M2[i][j] - target2[i][j]) for j in range(2)] for i in range(2)]
    print(f"[{tag}] mass residual: {r0}; momentum residual: {r1}; 2nd-moment residual: {r2}")
    return r0, r1, r2


# 1) rest state, shared denominator 24 e^2
f_rest = feq((0, 0), E_AXIS_ODD, LAM)
num = [sp.factor(sp.simplify(fa * 24 * e**2)) for fa in f_rest]
print("rest state f_alpha * 24 e^2:", num)
report("rest", f_rest, E_AXIS_ODD, (0, 0))

# 2) positive control: general velocity
report("general u", feq((ux, uy), E_AXIS_ODD, LAM), E_AXIS_ODD, (ux, uy))

# 3) negative controls
E_DIAG_ODD = [E_AXIS_ODD[0]] + E_AXIS_ODD[2:] + [E_AXIS_ODD[1]]  # odd alpha now diagonal
report("neg: lambda swapped onto diagonals", feq((0, 0), E_DIAG_ODD, LAM), E_DIAG_ODD, (0, 0))
report("neg: f0 coefficient 5/6 -> 2/3", feq((0, 0), E_AXIS_ODD, LAM,
       coef=(sp.Rational(2, 3), sp.Rational(1, 6))), E_AXIS_ODD, (0, 0))

# 4) numerical spot check (double precision) and f0 positivity bound
vals = {h: 1.3, g: 9.81, e: 10.0}
fn = [float(fa.subs(vals)) for fa in f_rest]
s0 = sum(fn)
sxx = sum(fn[a] * (E_AXIS_ODD[a][0] * 10.0) ** 2 for a in range(9))
print("numeric h=1.3 g=9.81 e=10: sum f =", repr(s0), " rel.err", abs(s0 - 1.3) / 1.3)
print("  Pxx =", repr(sxx), " target g h^2/2 =", repr(0.5 * 9.81 * 1.3**2),
      " rel.err", abs(sxx - 0.5 * 9.81 * 1.69) / (0.5 * 9.81 * 1.69))
print("f0 >= 0  <=>  g h / e^2 <=", sp.solve(sp.Eq(1 - sp.Rational(5, 6) * sp.Symbol("q"), 0))[0])

# 5) integer examples with exact fractions (D = 24 e^2 numerators)
from fractions import Fraction as Fr
from math import floor


def nums(hv, gv, ev):
    return 24 * ev**2, 24 * ev**2 * hv - 20 * gv * hv**2, 4 * gv * hv**2, gv * hv**2


for (hv, gv, ev) in [(1, 10, 4), (1, 10, 1), (3, 10, 5), (4, 10, 5)]:
    D, S0, Sa, Sd = nums(hv, gv, ev)
    pxx = Fr((2 * Sa + 4 * Sd) * ev**2, D)
    trunc = floor(Fr(S0, D)) + 4 * floor(Fr(Sa, D)) + 4 * floor(Fr(Sd, D))
    print(f"h={hv} g={gv} e={ev}: D={D} S0={S0} Sa={Sa} Sd={Sd} "
          f"sum/D={Fr(S0 + 4 * Sa + 4 * Sd, D)} Pxx={pxx} gh^2/2={Fr(gv * hv**2, 2)} "
          f"floor-sum={trunc} f0>=0:{S0 >= 0}")

# one pull-streaming step h'(x) = sum_a f_a^eq(x - e_a dt), flat bed, F = 0
# (Zhou 2022 Eqs. (21)-(22) with z_b const, F_j = 0)
VEC = [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (-1, -1), (1, -1)]


def step(src_depth, gv=10, ev=6):
    """src_depth[a] = depth at node x - e_a dt (source of population a)."""
    D = 24 * ev**2
    tot = Fr(0)
    qx = Fr(0)
    qy = Fr(0)
    for a, (vx, vy) in enumerate(VEC):
        _, S0, Sa, Sd = nums(src_depth[a], gv, ev)
        n = S0 if a == 0 else (Sa if a <= 4 else Sd)
        tot += Fr(n, D)
        qx += Fr(ev * vx * n, D)
        qy += Fr(ev * vy * n, D)
    return tot, qx, qy, qx / tot, qy / tot


base = [1] * 9
print("uniform h=1:", step(base))
w = base.copy(); w[1] = 2  # population moving +x comes from the west neighbour
print("west source h=2 (east-moving):", step(w))
w = base.copy(); w[3] = 2  # population moving -x comes from the east neighbour
print("east source h=2 (west-moving):", step(w))
w = base.copy(); w[5] = 2  # population moving (+1,+1) comes from the south-west neighbour
print("south-west source h=2 (NE-moving):", step(w))
