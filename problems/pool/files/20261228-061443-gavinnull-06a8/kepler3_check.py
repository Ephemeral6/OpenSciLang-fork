# Independent check of T^2/a^3 from JPL "Approximate Positions of the Planets", Table 1
# (Standish & Williams; mean ecliptic and equinox of J2000; valid 1800-2050).
# Inputs copied from https://ssd.jpl.nasa.gov/planets/approx_pos.html (Table 1).
# Units: a [au]; L-dot and varpi-dot [deg per Julian century of 36525 d].
from math import pi

TABLE1 = {  # name: (a, Ldot, varpi_dot)
    "Mercury": (0.38709927, 149472.67411175, 0.16047689),
    "Venus":   (0.72333566, 58517.81538729, 0.00268329),
    "EM Bary": (1.00000261, 35999.37244981, 0.32327364),
    "Mars":    (1.52371034, 19140.30268499, 0.44441088),
    "Jupiter": (5.20288700, 3034.74612775, 0.21252668),
    "Saturn":  (9.53667594, 1222.49362201, -0.41897216),
    "Uranus":  (19.18916464, 428.48202785, 0.40805281),
    "Neptune": (30.06992276, 218.45945325, -0.32241464),
}
# Sun/planet mass ratios (planet incl. satellites), IAU 2009/2015 system values
MRATIO = {"Mercury": 6023600.0, "Venus": 408523.71, "EM Bary": 328900.56,
          "Mars": 3098708.0, "Jupiter": 1047.3486, "Saturn": 3497.898,
          "Uranus": 22902.98, "Neptune": 19412.24}

JY = 365.25            # Julian year, d
SY = 365.256363004     # sidereal year (J2000), d
K = 0.01720209895      # Gaussian gravitational constant
GY = 2 * pi / K        # Gaussian year, d (period of massless body at a = 1 au)

print("Gaussian year 2pi/k = %.7f d" % GY)
print("massless-body T^2/a^3 in sidereal yr: %.8f ; in Julian yr: %.8f"
      % ((GY / SY) ** 2, (GY / JY) ** 2))
print()
hdr = "%-8s %12s %12s %12s %12s %10s %10s %10s"
print(hdr % ("body", "T[Jul yr]", "R_jul", "R_sid", "R_sid(n=L-w)",
             "dev_sid", "theory", "resid"))
rows = []
for name, (a, Ld, wd) in TABLE1.items():
    Tj = 36000.0 / Ld                      # Julian years (sidereal period from L-dot)
    Rj = Tj ** 2 / a ** 3
    Ts = Tj * JY / SY
    Rs = Ts ** 2 / a ** 3
    Ts2 = 36000.0 / (Ld - wd) * JY / SY    # period from n = Ldot - varpi_dot (anomalistic)
    Rs2 = Ts2 ** 2 / a ** 3
    theory = (GY / SY) ** 2 / (1.0 + 1.0 / MRATIO[name])   # T^2/a^3 = 4pi^2/(G(M+m))
    rows.append((name, Rs, theory))
    print("%-8s %12.7f %12.7f %12.7f %12.7f %+10.1e %10.7f %+10.1e"
          % (name, Tj, Rj, Rs, Rs2, Rs - 1, theory, Rs - theory))
print()
print("max |R_sid - 1| = %.2e (%s)" % max((abs(r[1] - 1), r[0]) for r in rows))
print("max |R_jul - 1| = %.2e" % max(abs((36000.0 / v[1]) ** 2 / v[0] ** 3 - 1)
                                    for v in TABLE1.values()))
for n, m in MRATIO.items():
    print("mass correction %-8s 1/(1+m/M)-1 = %+9.1f ppm" % (n, (1 / (1 + 1 / m) - 1) * 1e6))
print()
# Moon with the solar constant (1 sidereal yr^2 / au^3)
AU_KM = 149597870.7
a_moon = 384400.0 / AU_KM
T_yr = a_moon ** 1.5
T_h = T_yr * SY * 24
print("Moon a = %.6e au ; T(solar const) = %.4e sid yr = %.4f h" % (a_moon, T_yr, T_h))
print("ratio 27.321661 d / T = %.1f" % (27.321661 * 24 / T_h))
GM_SUN = 1.32712440018e11   # km^3/s^2
GM_EM = GM_SUN / MRATIO["EM Bary"]
T_em = 2 * pi * (384400.0 ** 3 / GM_EM) ** 0.5 / 86400
print("control: Moon period with G(M_E+M_M) = %.3f d" % T_em)
