# Independent recomputation for Polymers 2022, 14, 3937, Eq. (5).
# Inputs from the paper (Section 3): sigma_max ~ 80 MPa, tau_max ~ 60 MPa (T4, 59.38 N*m).
import math
import sympy as sp

# 1) Check that Eqs (1)-(3) as printed are the rectangular-rosette principal stresses,
#    i.e. tau_max(3) == (sigma_max(1) - sigma_min(2)) / 2 (in-plane maximum shear).
E, nu, ea, eb, ec = sp.symbols("E nu e_a e_b e_c", positive=True)
S = sp.sqrt((ea - eb) ** 2 + (eb - ec) ** 2)
smax = E / (2 * (1 - nu**2)) * ((1 + nu) * (ea + ec) + (1 - nu) * sp.sqrt(2) * S)
smin = E / (2 * (1 - nu**2)) * ((1 + nu) * (ea + ec) - (1 - nu) * sp.sqrt(2) * S)
tmax = E / (2 * (1 + nu)) * sp.sqrt(2) * S
print("tau_max - (smax-smin)/2 =", sp.simplify(tmax - (smax - smin) / 2))
# Cross-check against strain transformation (0/45/90 rosette, b at 45 deg):
ex, ey, gxy = ea, ec, 2 * eb - ea - ec
sx = E / (1 - nu**2) * (ex + nu * ey)
sy = E / (1 - nu**2) * (ey + nu * ex)
txy = E / (2 * (1 + nu)) * gxy
R = sp.sqrt(((sx - sy) / 2) ** 2 + txy**2)
print("(smax-center)^2 - R^2 =",sp.simplify(sp.expand((smax - (sx + sy) / 2) ** 2 - R**2)))
print("tmax^2 - R^2 =", sp.simplify(sp.expand(tmax**2 - R**2)))

# 2) Direct substitution into Eq. (5) as printed
s1, t = 80.0, 60.0
vm_direct = math.sqrt(s1**2 + 3 * t**2)
print(f"Eq5 direct sqrt(80^2+3*60^2) = {vm_direct:.6f} MPa (paper prints 131.14)")

# 3) Same Mohr circle: tau_max = R = (s1 - s2)/2 -> s2 = s1 - 2*tau
s2 = s1 - 2 * t
vm_principal = math.sqrt(s1**2 - s1 * s2 + s2**2)
print(f"sigma_min = {s2:.1f} MPa; von Mises from principals = {vm_principal:.6f} MPa")
print(f"sqrt(11200) = {math.sqrt(11200):.6f}")
print(f"FEA 139.66 vs direct: rel diff {(139.66-vm_direct)/139.66*100:.2f}%; vs principal: {(139.66-vm_principal)/139.66*100:.2f}%")


# 4) Gap between Eq5 combination and J from same-circle principals: symbolic and numeric
a, b = sp.symbols("s t", real=True)
J = a**2 - a * (a - 2 * b) + (a - 2 * b) ** 2
print("(s^2+3t^2) - J =", sp.factor(sp.expand(a**2 + 3 * b**2 - J)), "; numeric:", s1**2 + 3 * t**2 - vm_principal**2)
# 45 deg rotation of principal state (80,-40): sigma_x = sigma_y = 20, tau_xy = +-60
c = (s1 + s2) / 2
print("45deg rotated: sx=sy=", c, " txy=", (s1 - s2) / 2, " J=", c**2 - c * c + c**2 + 3 * ((s1 - s2) / 2) ** 2)

# 5) Synthetic control: uniaxial 80 MPa rotated with 3-4-5 direction cosines
from fractions import Fraction as F
cs, sn = F(4, 5), F(3, 5)
x, y, xy = 80 * cs**2, 80 * sn**2, 80 * cs * sn
print("3-4-5 rotation:", x, y, xy, " J=", x * x - x * y + y * y + 3 * xy * xy)

# 6) Table 1 first stage torque: 644 mm * 9.4 kg * 9.81 m/s^2
print("Table 1 torque [N*m] =", 0.644 * 9.4 * 9.81, "(Table 1 prints 59,385.82 N*mm)")
# 7) Energies 2024, 17, 4057, Table 4, 14 m/s row, 6 deg vs 15 deg
print("Energies T4 14 m/s 6deg-15deg =", round(14.094 - 10.032, 3), "MPa")

# Controls
# + pure shear tau=60: principals +60/-60; on the shear plane sigma=0 -> both forms agree
print("control pure shear:", math.sqrt(0 + 3 * 60**2), math.sqrt(60**2 + 60 * 60 + 60**2))
# - uniaxial 80: principals 80/0, in-plane tau_max=40; feeding (sigma_max, tau_max) into Eq5 overestimates
print("control uniaxial 80: Eq5 with (smax,tau_max) =", math.sqrt(80**2 + 3 * 40**2), " true =", 80.0)
