# Independent check: first free-free torsional frequency of a circular rod
# does not determine E when density is unknown.
# Uses only sympy and mpmath; no input files.
import sympy as sp
import mpmath as mp

mp.mp.dps = 30

# 1) Exact 3-D linear elasticity: the torsional field u_theta = r*cos(pi z/L)*exp(i w t)
#    solves Navier's equations and leaves the lateral surface r=a and the ends z=0,L
#    traction free, giving w = (pi/L)*sqrt(G/rho), i.e. f = (1/2L) sqrt(G/rho).
r, z, L, G, rho, w = sp.symbols('r z L G rho omega', positive=True)
ut = r * sp.cos(sp.pi * z / L)
# for u = (0, u_theta(r,z), 0): div u = 0, Navier reduces to G*(vector Laplacian)_theta = -rho w^2 u_theta
lap_theta = sp.diff(ut, r, 2) + sp.diff(ut, r) / r - ut / r**2 + sp.diff(ut, z, 2)
eq = sp.simplify(G * lap_theta + rho * w**2 * ut)
w_sol = sp.solve(sp.Eq(eq, 0), w)
s_rtheta = sp.simplify(G * (sp.diff(ut, r) - ut / r))   # traction on r = a
s_ztheta = sp.simplify(G * sp.diff(ut, z))              # traction on z = 0, L
print("Navier residual coefficient:", sp.factor(eq))
print("omega solution:", w_sol)
print("sigma_r_theta (any r):", s_rtheta)
print("sigma_z_theta at z=0, z=L:", s_ztheta.subs(z, 0), sp.simplify(s_ztheta.subs(z, L)))

def f_t1(E, nu, rho, L):
    G = E / (2 * (1 + nu))
    return mp.sqrt(G / rho) / (2 * L)

def E_from_f(f, nu, rho, L):  # Leon & Chen 2019, Eq. (10)
    return 8 * rho * L**2 * f**2 * (1 + nu)

# 2) Positive control: Leon & Chen 2019 Table 2 "Exact" torsional column
#    (rho = 2400 kg/m^3, L = 0.300 m; E, nu from Table 1)
table = [(25.0, 0.1, 3626.66), (25.0, 0.15, 3546.943), (25.0, 0.2, 3472.262),
         (10.0, 0.2, 2195.749), (20.0, 0.2, 3105.793), (30.0, 0.2, 3803.585)]
print("\nControl vs Table 2 (exact torsional, Hz):")
for E, nu, ref in table:
    f = f_t1(mp.mpf(E) * 10**9, mp.mpf(nu), 2400, mp.mpf('0.3'))
    print(f"  E={E} GPa nu={nu}: mine={mp.nstr(f, 10)}  paper={ref}  rel diff={mp.nstr((f - ref) / ref, 3)}")

# 3) Counterexample: same L, D, nu, f; different rho -> different E
L0, nu0 = mp.mpf('0.3'), mp.mpf('0.3')
rodA = dict(E=mp.mpf('70e9'), rho=mp.mpf('2700'))
fA = f_t1(rodA['E'], nu0, rodA['rho'], L0)
rodB_rho = mp.mpf('7800')
rodB_E = E_from_f(fA, nu0, rodB_rho, L0)
fB = f_t1(rodB_E, nu0, rodB_rho, L0)
print("\nCounterexample (L=0.3 m, nu=0.3, any diameter):")
print("  rod A: E=70 GPa, rho=2700 -> f =", mp.nstr(fA, 15), "Hz")
print("  rod B: rho=7800 -> E =", mp.nstr(rodB_E / 1e9, 15), "GPa, f =", mp.nstr(fB, 15), "Hz")
print("  |fA-fB|/fA =", mp.nstr(abs(fA - fB) / fA, 3), "; E_B/E_A =", mp.nstr(rodB_E / rodA['E'], 15),
      "= rho_B/rho_A =", mp.nstr(rodB_rho / rodA['rho'], 15))
# Variant: same rho, different nu, same G -> same f, different E
EC = 2 * (rodA['E'] / (2 * (1 + nu0))) * (1 + mp.mpf('0.2'))
fC = f_t1(EC, mp.mpf('0.2'), rodA['rho'], L0)
print("  rod C: rho=2700, nu=0.2 -> E =", mp.nstr(EC / 1e9, 15), "GPa, f =", mp.nstr(fC, 15), "Hz")

# 4) Negative control: same rho, nu, L but E differs -> f differs
fD = f_t1(mp.mpf('80e9'), nu0, rodA['rho'], L0)
print("\nNegative control: E=80 GPa, rho=2700 -> f =", mp.nstr(fD, 15), "Hz (differs from rod A)")

# 5) Comparison with numbers stated in the record under review (added after the blind pass)
from fractions import Fraction as F
print("\nRecord pair (L=1 m, nu=1/4):")
for rho_, E_ in [(2500, 25 * 10**9), (5000, 50 * 10**9)]:
    G_ = F(E_) / (2 * (1 + F(1, 4)))
    f2 = G_ / rho_ / (4 * 1**2)          # f^2 = G/(rho*4L^2)
    print(f"  rho={rho_}: G={G_ / 10**9} GPa, f^2={f2}, E from Eq.(10)={8 * rho_ * 1 * 1000**2 * (1 + F(1, 4)) / 10**9} GPa")
print("Table 7/8 rods, Method 1 E via Eq.(10) from printed inputs (GPa):")
for name, rho_, Lmm, fT, nu_, Erep in [("Aluminum", "2780.56", "736.60", "2083.02", "0.434", "75.12"),
                                        ("Steel", "8143.13", "279.4", "5686.97", "0.332", "219.10"),
                                        ("Concrete", "2288.75", "622.30", "1972.06", "0.283", "35.38")]:
    E_ = 8 * F(rho_) * (F(Lmm) / 1000)**2 * F(fT)**2 * (1 + F(nu_)) / 10**9
    print(f"  {name}: {float(E_):.10f}  reported {Erep}  rel diff {float((E_ - F(Erep)) / F(Erep)):.3e}")
nmax = 8 * 20000 * 1000**2 * 1000**2 * (64 + 31)
print("Integer bound: max num =", nmax, "< 2^64 =", 2**64, ":", nmax < 2**64, "; max den =", 10**6 * 64)
