# Independent check of Oresta, Fabbiano & Vacca, Appl. Sci. 2020, 10, 8242.
# (1) Nu gain from printed values; (2) Eq. (9)-(11) LSC fit on synthetic probes built from Table 1.
from fractions import Fraction
import math
import numpy as np

nu0, nu1 = Fraction("4.718"), Fraction("13.13")
g = nu1 / nu0
print("Nu gain exact =", g, "=", float(g))
# interval if printed decimals are rounded to last digit
lo = (nu1 - Fraction(1, 200)) / (nu0 + Fraction(1, 20000))
hi = (nu1 + Fraction(1, 200)) / (nu0 - Fraction(1, 20000))
print("rounding interval = [%.5f, %.5f]" % (float(lo), float(hi)))

# least-squares normal equations for 8 equally spaced probes
th = np.arange(8) * np.pi / 4
M = np.array([[np.sum(np.sin(th) ** 2), np.sum(np.sin(th) * np.cos(th))],
              [np.sum(np.sin(th) * np.cos(th)), np.sum(np.cos(th) ** 2)]])
print("normal matrix =", np.round(M, 12).tolist(), "sum sin, cos =", round(np.sum(np.sin(th)), 12), round(np.sum(np.cos(th)), 12))

table1 = [(500.0, 5.019e-1, 1.037e-1, 6.141),
          (521.8, 4.547e-1, 5.404e-2, 2.942),
          (530.0, 4.960e-1, 6.910e-3, 4.124)]
two_pi = 2 * math.pi
print("time  theta_table  arctg(A/B)  arctg mod 2pi  atan2 mod 2pi  delta_fit  psi_m_fit  max|fit-data|")
for t, pm, dl, tc in table1:
    psi = pm + dl * np.cos(th - tc)          # Eq. (9) with Table 1 parameters
    psim = psi.mean()
    A = 0.25 * np.sum(psi * np.sin(th))      # Eq. (11)
    B = 0.25 * np.sum(psi * np.cos(th))
    a_pr = math.atan(A / B)                  # Eq. (10) printed: arctg(A/B), principal value
    a_q = math.atan2(A, B) % two_pi
    fit = psim + A * np.sin(th) + B * np.cos(th)
    print("%5.1f  %.3f  %+.4f  %.4f  %.4f  %.4e  %.4e  %.1e" % (
        t, tc, a_pr, a_pr % two_pi, a_q, math.hypot(A, B), psim, np.max(np.abs(fit - psi))))

# negative control: angle in the principal range is recovered by plain arctg
psi = 0.5 + 0.1 * np.cos(th - 0.7)
A = 0.25 * np.sum(psi * np.sin(th)); B = 0.25 * np.sum(psi * np.cos(th))
print("control theta=0.7: arctg =", round(math.atan(A / B), 6), "atan2 =", round(math.atan2(A, B), 6))
