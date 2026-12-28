# Independent check of Condruz et al., Mater. Plast. 57(2) 2020, Table 1 (p.47) and p.49 "94 mm".
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad

# Table 1 printed values
N = 3
c1, c2 = F(7, 100), F(45, 1000)      # m
s1, s2 = F(1, 2), F(35, 100)         # solidity

print("1) Radius from sigma = N c / R (exact fractions)")
R1, R2 = N * c1 / s1, N * c2 / s2
print("   R1 =", R1, "=", float(R1), "m;  R2 =", R2, "=", float(R2), "m")
print("   if sigma = N c / D: D1 = %.4f, D2 = %.4f m (R = %.4f, %.4f)" % (R1, R2, R1 / 2, R2 / 2))
print("   sigma1/sigma2 =", s1 / s2, "; c1/c2 =", c1 / c2, "(equal radius needs these equal)")

print("2) Rounding intervals for a common R")
for lab, h1, h2 in [("sigma1=0.50+-0.005, sigma2=0.35+-0.005", 0.005, 0.005),
                    ("sigma1=0.5+-0.05,  sigma2=0.35+-0.005", 0.05, 0.005)]:
    a1, b1 = N * 0.07 / (0.5 + h1), N * 0.07 / (0.5 - h1)
    a2, b2 = N * 0.045 / (0.35 + h2), N * 0.045 / (0.35 - h2)
    lo, hi = max(a1, a2), min(b1, b2)
    print("   %s: R1 in [%.4f,%.4f], R2 in [%.4f,%.4f], overlap %s" %
          (lab, a1, b1, a2, b2, "[%.4f,%.4f]" % (lo, hi) if lo <= hi else "none"))
# negative control: a self-consistent table would give equal R
print("   control: sigma2 = sigma1*c2/c1 =", float(s1 * c2 / c1), "would give R2 =", float(N * c2 / (s1 * c2 / c1)))

print("3) NACA 0021 perimeter (standard NACA 4-digit thickness distribution)")
def perim(t, c, a4):
    def dy(x):  # d(y_t)/dx for x in (0,1], y_t = 5t(0.2969 sqrt x - 0.1260x - 0.3516x^2 + 0.2843x^3 + a4 x^4)
        return 5 * t * (0.2969 * 0.5 / np.sqrt(x) - 0.1260 - 2 * 0.3516 * x + 3 * 0.2843 * x**2 + 4 * a4 * x**3)
    # substitute x = u^2 to remove the sqrt singularity at the leading edge
    f = lambda u: np.sqrt(1 + dy(u * u) ** 2) * 2 * u
    L, _ = quad(f, 0, 1, limit=400, epsabs=1e-13)
    yte = 5 * t * (0.2969 - 0.1260 - 0.3516 + 0.2843 + a4)
    return c * 2 * L, c * 2 * yte  # both surfaces; trailing-edge gap thickness
for a4, lab in [(-0.1015, "open TE (a4=-0.1015)"), (-0.1036, "closed TE (a4=-0.1036)")]:
    for c in (45.0, 70.0):
        P, gap = perim(0.21, c, a4)
        print("   %s c=%.0f mm: perimeter %.3f mm, TE gap %.3f mm, perimeter incl. TE base %.3f mm" % (lab, c, P, gap, P + gap))
# controls: thickness -> 0 gives 2c; polyline check of the integral
P0, _ = perim(1e-9, 45.0, -0.1015)
x = (1 - np.cos(np.linspace(0, np.pi, 200001))) / 2
y = 5 * 0.21 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1015 * x**4)
Ppoly = 2 * 45.0 * np.sum(np.hypot(np.diff(x), np.diff(y)))
print("   control t->0: %.6f mm (expect 90)" % P0, "; polyline 200k pts c=45 open TE: %.3f mm" % Ppoly)
print("   ply width check p.49: 94 + 6 =", 94 + 6, "mm vs. cut width 100 mm")
