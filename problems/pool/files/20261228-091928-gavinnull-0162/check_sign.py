# Independent check of Lee et al. (2025, ApJL 988 L16; arXiv:2507.12658v1) sec. 3.3:
# E_A = int int F da dt, F = (1/2) rho u^2 V_A  (Eq. 1); equipartition rho u^2 = Bz^2/(4 pi);
# paper's reduced form E = c tau E_perp phi_z / (8 pi), E_perp = u Bz / c, phi_z = Bz A.
# Uniform field, uniform u over area A and lifetime tau. Gaussian cgs units.
import sympy as sp

B, u, A, tau, c, rho = sp.symbols("B u A tau c rho", real=True)
up = sp.symbols("u_p", positive=True)

# 1) symbolic: Eq.(1) with V_A = |B|/sqrt(4 pi rho), rho fixed by equipartition
rho_eq = B**2 / (4 * sp.pi * up**2)
VA = sp.Abs(B) / sp.sqrt(4 * sp.pi * rho_eq)
VA = sp.simplify(VA)
E_eq1 = sp.simplify(sp.Rational(1, 2) * rho_eq * up**2 * VA * A * tau)
E_paper = sp.simplify(c * tau * (up * B / c) * (B * A) / (8 * sp.pi))
print("V_A under equipartition         :", VA)
print("Eq.(1) uniform  E_A             :", E_eq1)
print("paper form c tau E_perp phi /8pi:", E_paper)
print("difference                      :", sp.simplify(E_eq1 - E_paper))
print("E_paper(B) - E_paper(-B)        :", sp.simplify(E_paper - E_paper.subs(B, -B)))

# 2) negative controls: sign-sensitive variants
VA_signed = B / sp.sqrt(4 * sp.pi * rho_eq)
F_signed = sp.Rational(1, 2) * rho_eq * up**2 * VA_signed
print("control: signed V_A, F(B)+F(-B) :", sp.simplify(F_signed + F_signed.subs(B, -B)), "(0 => F odd in B)")
E_one = c * tau * (up * sp.Abs(B) / c) * (B * A) / (8 * sp.pi)
print("control: |E_perp| with signed phi, E(B)+E(-B):", sp.simplify(E_one + E_one.subs(B, -B)), "(0 => E odd in B)")

# 3) numbers
vals = {up: sp.Integer(10)**5, A: sp.Integer(10)**15, tau: 120, c: sp.Integer(29979245800)}  # c in cm/s
for Bz in (300, -300):
    s = {**vals, B: Bz}
    Eperp = (up * B / c).subs(s)
    phi = (B * A).subs(s)
    prod = (c * tau * Eperp * phi).subs(s)
    E = prod / (8 * sp.pi)
    print(f"Bz={Bz:+d} G: E_perp={float(Eperp):+.6e} statV/cm = {float(Eperp)*299.792458:+.4f} V/cm, "
          f"phi_z={float(phi):+.3e} Mx, c*tau*E_perp*phi={float(prod):.6e} erg, E={float(E):.6e} erg")
F = (B**2 * up / (8 * sp.pi)).subs({**vals, B: 300})
print(f"local F = Bz^2 u/(8 pi) = {float(F):.6e} erg s^-1 cm^-2 = {float(F)*1e-3:.6e} W m^-2")
print(f"ratio to paper's ~5 kW m^-2: {float(F)*1e-3/5e3:.2f}")
# Bz needed for 5 kW/m^2 at u = 1 km/s, and u needed at Bz = 300 G
print(f"Bz for 5 kW/m^2 at u=1 km/s: {float(sp.sqrt(5e6*8*sp.pi/1e5)):.2f} G; "
      f"u for 5 kW/m^2 at 300 G: {float(5e6*8*sp.pi/9e4):.1f} cm/s")
