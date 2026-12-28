# Independent check of the Table 3 node arithmetic and the C1 Hermite + bump construction.
# Data: Energies 2020, 13(17), 4334, Section 3, Table 3, "Present study" row.
import sympy as sp
from fractions import Fraction as Fr

rows = {
    1000: ("3.808 3.753 3.625 3.392 2.878 1.988 1.216", "3.027"),
    10000: ("5.976 5.922 5.746 5.429 4.767 3.319 1.527", "4.826"),
}
u, d, e, yi = sp.symbols("u d epsilon y_i", real=True)
Fexpr = yi - d * (3 * u**2 - 2 * u**3)
bump = 16 * e * u**2 * (1 - u) ** 2
Gexpr = Fexpr + bump

# 1. symbolic properties of one 30-degree cell (u in [0,1])
print("F(0), F(1):", sp.simplify(Fexpr.subs(u, 0)), sp.simplify(Fexpr.subs(u, 1)))
print("G(0)-F(0), G(1)-F(1):", bump.subs(u, 0), bump.subs(u, 1))
dG = sp.factor(sp.diff(Gexpr, u))
print("G'(u) =", dG)
print("G'(u) - u(1-u)[-6d+32e(1-2u)] =",
      sp.simplify(sp.diff(Gexpr, u) - u * (1 - u) * (-6 * d + 32 * e * (1 - 2 * u))))
print("G'(0), G'(1):", sp.diff(Gexpr, u).subs(u, 0), sp.diff(Gexpr, u).subs(u, 1))
print("int_0^1 F du =", sp.simplify(sp.integrate(Fexpr, (u, 0, 1))), " (trapezoid = y_i - d/2)")
print("int_0^1 bump du =", sp.integrate(bump, (u, 0, 1)))

# 2. mirror decomposition identity
L, R, l, r = sp.symbols("L R l r")
T, Tn, Tf = (L + R) / 2, (L + R) / 2, (l + r) / 2
print("mirror bias T_hat - T =", sp.simplify(L - (L + R) / 2))
print("Delta T_hat - Delta T - Delta(L-R)/2 =",
      sp.simplify((L - l) - ((L + R) / 2 - (l + r) / 2) - ((L - R) - (l - r)) / 2))

# 3. numbers
eps = Fr(1, 100)
for ra, (s, pub) in rows.items():
    y = [Fr(v) for v in s.split()]
    ds = [a - b for a, b in zip(y, y[1:])]
    dmin = min(ds)
    trap = (sum(y[1:-1]) + (y[0] + y[-1]) / 2) / 6
    simp = (y[0] + 4 * (y[1] + y[3] + y[5]) + 2 * (y[2] + y[4]) + y[6]) / 18
    bumped = trap + 16 * eps / 30
    print(f"\nRa={ra}: monotone decreasing={all(x > 0 for x in ds)}, d_min={float(dmin)}, "
          f"6*d_min={float(6*dmin)}, 32*eps={float(32*eps)}, condition={6*dmin > 32*eps}")
    print(f"  trapezoid mean = {trap} = {float(trap):.7f}; Simpson mean = {float(simp):.7f}; published {pub}")
    print(f"  bumped (eps=0.01) = {bumped} = {float(bumped):.7f}; gap = {bumped - trap}")
    print(f"  trap < pub < bumped: {trap < Fr(pub) < bumped}")
    # dense numeric check of positivity / monotonicity of both curves on [0,180]
    worst_dG, minG = -1e9, 1e9
    for i in range(6):
        Gi = sp.lambdify(u, Gexpr.subs({yi: y[i], d: ds[i], e: eps}))
        dGi = sp.lambdify(u, sp.diff(Gexpr, u).subs({yi: y[i], d: ds[i], e: eps}))
        for k in range(1, 2000):
            uu = k / 2000
            worst_dG = max(worst_dG, dGi(uu))
            minG = min(minG, Gi(uu))
    print(f"  max G' over open cells = {worst_dG:.3e} (must be <0); min G = {minG:.4f} (must be >0)")
    if ra == 1000:
        for ee in (Fr(45, 10000), Fr(5, 1000)):
            g = trap + 16 * ee / 30
            print(f"  eps={float(ee)}: mean={float(g):.7f}, displays {float(g):.3f}")
        print("  gap between the two =", 16 * (Fr(5, 1000) - Fr(45, 10000)) / 30)
        # smallest/largest eps whose mean still rounds to 3.027
        lo = (Fr("3.0265") - trap) * 30 / 16
        hi = (Fr("3.0275") - trap) * 30 / 16
        print(f"  eps range giving 3.027 display: [{float(lo):.6f}, {float(hi):.6f})")
