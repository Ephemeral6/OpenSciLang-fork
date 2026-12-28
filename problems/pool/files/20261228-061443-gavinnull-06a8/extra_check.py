# Extra checks: JPL Table 2a (3000 BC - 3000 AD) T^2/a^3, Galilean satellites, integer widths.
# Table 2a inputs copied from https://ssd.jpl.nasa.gov/planets/approx_pos.html (a [au], L-dot [deg/Cy]).
TABLE2A = {
    "Mercury": (0.38709843, 149472.67486623), "Venus": (0.72332102, 58517.81560260),
    "EM Bary": (1.00000018, 35999.37306329), "Mars": (1.52371243, 19140.29934243),
    "Jupiter": (5.20248019, 3034.90371757), "Saturn": (9.54149883, 1222.11494724),
    "Uranus": (19.18797948, 428.49512595), "Neptune": (30.06952752, 218.46515314),
}
MRATIO = {"Mercury": 6023600.0, "Venus": 408523.71, "EM Bary": 328900.56, "Mars": 3098708.0,
          "Jupiter": 1047.3486, "Saturn": 3497.898, "Uranus": 22902.98, "Neptune": 19412.24}
k = {p: (36000.0 / L) ** 2 / a ** 3 for p, (a, L) in TABLE2A.items()}   # Julian yr^2/au^3
print("Table 2a: body  K_jul  dev_vs_EMB[ppm]  mass_pred_vs_EMB[ppm]")
for p in k:
    pred = ((1 + 1 / MRATIO["EM Bary"]) / (1 + 1 / MRATIO[p]) - 1) * 1e6
    print("%-8s %.7f %+9.1f %+9.1f" % (p, k[p], (k[p] / k["EM Bary"] - 1) * 1e6, pred))
print("max |K-1| = %.5f %%" % (100 * max(abs(v - 1) for v in k.values())))

# Galilean satellites, NSSDC Jovian Satellite Fact Sheet: a [10^3 km], sidereal period [d]
AU = 149597870.7
GAL = {"Io": (421.8, 1.769138), "Europa": (671.1, 3.551181),
       "Ganymede": (1070.4, 7.154553), "Callisto": (1882.7, 16.689017)}
ks = {s: (t / 365.25) ** 2 / (a * 1e3 / AU) ** 3 for s, (a, t) in GAL.items()}
for s, v in ks.items():
    print("%-9s K = %.3f Julian yr^2/au^3" % (s, v))
print("spread (max-min)/min = %.2e ; Msun/MJup(system, IAU) = %.4f"
      % ((max(ks.values()) - min(ks.values())) / min(ks.values()), MRATIO["Jupiter"]))
print("Callisto with solar K=1: %.4f d" % ((1882.7e3 / AU) ** 1.5 * 365.25))

# Fixed-point cross products (a in milli-au, T in days) quoted in the record
l, r = 60190 ** 2 * 19189 ** 3, 30687 ** 2 * 30070 ** 3
print(l, l.bit_length(), r, r.bit_length(), "%.4e" % ((l - r) / r))
print(l % 2 ** 64, r % 2 ** 64, "%.4f" % ((l % 2 ** 64 - r % 2 ** 64) / (r % 2 ** 64)))
print("Earth-Neptune bits:", (365 ** 2 * 30070 ** 3).bit_length(),
      " worst-case bits:", ((2 ** 17 - 1) ** 2 * 65535 ** 3).bit_length())
