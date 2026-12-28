# Independent recomputation of the illustrative numbers attached to legacy-4d95a82bd302.
# Inputs: L = 20 ft (Hooke p.[3]), d = 0.5 mm, E = 20.0e10 Pa, g = 9.80665 m/s^2 (assumed by the record).
from math import pi

# 1. Anagram printed on p.[1]: "c e i i i n o s s s t t u u" vs "Ut tensio sic vis" (v printed as u)
printed = sorted("ceiiinosssttuu")
solved = sorted("uttensiosicuis")
print("anagram letters equal:", printed == solved, "".join(printed))

# 2. Linear wire example
g = 9.80665
L = 20 * 0.3048
d = 0.5e-3
E = 20.0e10
A = pi * d ** 2 / 4
k = E * A / L
ext = [m * g / k * 1e3 for m in (1, 2, 3, 4)]
print("A m^2 = %.5e  k N/m = %.2f" % (A, k))
print("extensions mm:", ["%.4f" % e for e in ext], "ratios:", ["%.6f" % (e / ext[0]) for e in ext])
print("stress at 4 kg MPa = %.2f" % (4 * g / A / 1e6))

# 3. Baseline errors: equilibrium length 100 mm under own weight, 10 mm per unit weight
base = 100.0
L1, L2 = base + 10, base + 20
print("total-length ratio = %.6f, extension ratio = %.6f" % (L2 / L1, (L2 - base) / (L1 - base)))
pan = 5.0  # pan counted as half a unit weight but not subtracted from the zero
print("pan-not-zeroed ratio = %.6f" % ((pan + 20) / (pan + 10)))

# 4. Bilinear model past an assumed 250 MPa proportional limit, tangent modulus E/100
Fp = 250e6 * A
xp = Fp / k
F = 1.5 * Fp
x_lin = F / k
x_bil = xp + (F - Fp) / (k / 100)
print("Fp N = %.3f  xp mm = %.3f  F N = %.3f" % (Fp, xp * 1e3, F))
print("linear mm = %.3f  bilinear mm = %.3f  ratio = %.3f  set after elastic unload mm = %.3f"
      % (x_lin * 1e3, x_bil * 1e3, x_bil / x_lin, (x_bil - F / k) * 1e3))
