# Independent exact check of Eq. (6), Lee, Ham & Kim, Materials 2025, 18(1), 154:
#   1/E_r = (1-nu_i^2)/E_i + (1-nu_f^2)/E_f * (1-X) + (1-nu_s^2)/E_s * X
# Write C_i, C_f, C_s for the three compliance terms (1/GPa) and M = 1/E_r.
import sympy as sp
from fractions import Fraction as F

M, Ci, Cf, Cs, X = sp.symbols('M C_i C_f C_s X')
eq6 = sp.Eq(M, Ci + Cf*(1 - X) + Cs*X)

# (a) X known: solve for C_f
sol_Cf = sp.solve(eq6, Cf)
print("C_f from Eq.(6) with X known:", sol_Cf)
print("dM/dC_f =", sp.diff(eq6.rhs, Cf), " -> invertible iff X != 1")
# paper's direction: E_f known, solve for X
sol_X = sp.solve(eq6, X)
print("X from Eq.(6) with C_f known:", sol_X, " -> requires C_s != C_f")

# Exact rational example with the paper's inputs (Section 3, Table 1):
# indenter E_i = 1140 GPa, nu_i = 0.07; Cu film E_f = 130 GPa, nu_f = 0.3;
# polyimide substrate E_s = 3.61 GPa, nu_s = 0.3. X = 1/4 chosen as a test value.
ci = (1 - F(7, 100)**2) / 1140
cf = (1 - F(3, 10)**2) / 130
cs = (1 - F(3, 10)**2) / F(361, 100)
x = F(1, 4)
m = ci + cf*(1 - x) + cs*x
print("C_i =", ci, " C_f =", cf, " C_s =", cs)
print("forward M = 1/E_r =", m, " E_r =", 1/m, "GPa ~", float(1/m))
cf_back = (m - ci - cs*x) / (1 - x)
print("recovered C_f =", cf_back, " equal:", cf_back == cf,
      " E_f =", (1 - F(3, 10)**2)/cf_back)
x_back = (m - ci - cf) / (cs - cf)
print("recovered X (E_f known) =", x_back, " equal:", x_back == x)

# (b) X unknown, one measurement M: family C_f(X) = (M - C_i - C_s X)/(1 - X)
for x2 in [F(0), F(1, 8), F(1, 4), F(1, 3)]:
    cf2 = (m - ci - cs*x2) / (1 - x2)
    m2 = ci + cf2*(1 - x2) + cs*x2
    print(f"X={x2}: C_f={cf2} (>0: {cf2 > 0}), E_f={float((1-F(3,10)**2)/cf2):.6g} GPa,"
          f" residual M2-M = {m2 - m}")
# admissible upper bound on X for C_f > 0: X < (M - C_i)/C_s
print("C_f>0 requires X <", (m - ci)/cs, "~", float((m - ci)/cs))
# Jacobian of the single measurement map (C_f, X) -> M has rank 1 < 2
J = sp.Matrix([[sp.diff(eq6.rhs, Cf), sp.diff(eq6.rhs, X)]])
print("Jacobian", J, "rank", J.rank())

# Negative control: X = 1 makes C_f drop out (no recovery)
print("X=1: M =", sp.simplify(eq6.rhs.subs(X, 1)))
