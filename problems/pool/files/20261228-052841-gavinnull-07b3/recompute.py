# Independent recomputation of the worked numbers in legacy-a643f79eb26a (written from Ohm's equations, not from the record's script)
from fractions import Fraction as F
import math
# Ohm section 18: u = (A/L) y - O + c ; section 24: S = A/L ; section 12: S = kappa*omega du/dx
lam = [F(1,2), F(5,2)]; a = F(3,2)            # liquid, wire; single tension at wire->liquid junction
A = a; L = sum(lam); S = A/L
u = lambda y, O: A/L*y - O
du0 = u(lam[0], 0) - u(0, 0); du1 = u(L, 0) - u(lam[0], 0)
print("A", A, "L", L, "S", S, "du_liquid", du0, "du_wire", du1, "S*lam", [S*l for l in lam])
print("closure after jump", u(L, a) - u(0, 0))
print("A read as terminal voltage: overestimate of wire du =", (A - du1)/du1)
for g in [10, 1e3, 1e6, 1e9]:
    s = 1.5/(3.0 + g)
    print("gap %g S %.10g S*gap %.10g wire_du %.3e" % (g, s, s*g, s*2.5))
rho = 1.68e-8
print("Cu 10 m, 1 mm^2: %.6f ohm" % (rho*10/1e-6))
r1, r2, l = 0.5e-3, 1.5e-3, 1.0
exact = rho*l/(math.pi*r1*r2)                     # integral of rho dx / (pi r(x)^2), r linear
area = lambda r: math.pi*r*r
cases = {"ends_mean": (area(r1)+area(r2))/2, "mid": area((r1+r2)/2), "len_mean": math.pi*(r1*r1+r1*r2+r2*r2)/3, "min": area(r1)}
print("frustum exact %.6e" % exact)
for k, A_ in cases.items():
    print(k, "%.6e ratio %.6f" % (rho*l/A_, rho*l/A_/exact))