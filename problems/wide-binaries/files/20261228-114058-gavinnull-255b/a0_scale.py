"""Unit conversions for the wide-a0-scale question (OpenSciLang, topic wide-binaries).

Constants: IAU nominal GM_sun, IAU 2012 au, a0 = 1.2e-10 m s^-2 (the value
stated in all four papers checked). Run: python a0_scale.py
Needs numpy and scipy only.
"""
import numpy as np
from scipy import integrate, optimize

GM_SUN = 1.32712440018e20   # m^3 s^-2
AU = 1.495978707e11         # m
A0 = 1.2e-10                # m s^-2
KAU = 1e3 * AU


def r_m_au(m, a0=A0):
    """MOND radius sqrt(G M / a0) in au."""
    return np.sqrt(GM_SUN * m / a0) / AU


def g_n(m, s_kau):
    """G M / s^2 in m s^-2 for s in kau."""
    return GM_SUN * m / (s_kau * KAU) ** 2


def s_at_g(m, g):
    """Separation (kau) where G M / s^2 = g."""
    return np.sqrt(GM_SUN * m / g) / KAU


def mass_for(s_kau, g):
    """Total mass (M_sun) for which G M / s^2 = g at separation s."""
    return g * (s_kau * KAU) ** 2 / GM_SUN


print("== Step 1: r_M = sqrt(G M / a0), a0 = %.3g m s^-2" % A0)
for m in (1.0, 1.5, 2.0):
    r = r_m_au(m)
    print("  M = %.1f Msun: r_M = %.6g m = %.4f au = %.3g kau" % (m, r * AU, r, r / 1e3))
print("  a0 sensitivity (M = 1): a0 = 1.0e-10 -> %.0f au; 1.2e-10 -> %.0f au; 1.25e-10 -> %.0f au"
      % (r_m_au(1, 1.0e-10), r_m_au(1, 1.2e-10), r_m_au(1, 1.25e-10)))

print("\n== Step 2: G M / s^2 for M = 1.5 Msun (also 1.0 and 2.0 for reference)")
for s in (2.0, 30.0):
    for m in (1.0, 1.5, 2.0):
        g = g_n(m, s)
        print("  s = %4.0f kau, M = %.1f: gN(s) = %.4e m s^-2, gN/a0 = %.4g, s/r_M = %.4f"
              % (s, m, g, g / A0, s * 1e3 / r_m_au(m)))

print("\n== Step 3a: boundaries stated in kau -> s/r_M and gN(s)/a0 (projected, r = s)")
cuts_kau = [("Chae24 'Gamma=0' s<~1", 1.0), ("Chae24 Newtonian s<2", 2.0),
            ("Chae24 MOND s>~5", 5.0), ("Banik24 lower 2", 2.0), ("Banik24 upper 30", 30.0),
            ("Pittordis25 lower 1.25", 1.25), ("Pittordis25 bin6 lower 7.07", 10 / np.sqrt(2)),
            ("Pittordis25 upper 20", 20.0), ("Yoon25 lower 0.2", 0.2),
            ("Yoon25 perspective 30", 30.0), ("Yoon25 upper 50", 50.0)]
masses = (0.464, 1.0, 1.5, 2.0, 4.31)
print(("  %-28s" % "cut" + "".join("  M=%-5g s/rM  gN/a0 " % m for m in masses)).rstrip())
for name, s in cuts_kau:
    row = "  %-28s" % name
    for m in masses:
        q = s * 1e3 / r_m_au(m)
        row += "  %6.3f %8.3f      " % (q, q ** -2)
    print(row.rstrip())

print("\n== Step 3b: boundaries stated in s/r_M -> s (kau); gN/a0 projected and via Chae Eq.23 (r = 1.2 s)")
for name, q in [("Chae24 deep-Newton upper 0.055", 0.055), ("Chae24 0.15", 0.15),
                ("Chae24 transition 0.3", 0.3), ("Chae24 0.5", 0.5), ("Chae24 MOND 0.7", 0.7),
                ("Chae24 0.75", 0.75), ("Chae24 0.8", 0.8), ("r = r_M, s/rM = 1", 1.0),
                ("Chae24 1.6", 1.6), ("Chae24 2.5", 2.5), ("Yoon25 Fig.3 last bin 2", 2.0)]:
    s = [q * r_m_au(m) / 1e3 for m in (1.0, 1.5, 2.0)]
    print("  %-32s s = %6.2f / %6.2f / %6.2f kau (M=1/1.5/2); gN(s)/a0 = %7.3f; Eq.23 gN/a0 = %7.3f (%.3e m s^-2)"
          % (name, s[0], s[1], s[2], q ** -2, (1.2 * q) ** -2, A0 * (1.2 * q) ** -2))

print("\n== Step 3c: boundaries stated as gN -> s (kau), projected (r = s) and r = 1.2 s")
for name, g in [("gN = 1e-9", 1e-9), ("gN = a0 = 1.2e-10", A0), ("gN = 1e-10", 1e-10),
                ("gN = 10^-10.3", 10 ** -10.3), ("gN = 1e-11", 1e-11)]:
    s = [s_at_g(m, g) for m in (1.0, 1.5, 2.0)]
    print("  %-20s r = s: %6.2f / %6.2f / %6.2f kau; r = 1.2 s: s = %6.2f / %6.2f / %6.2f kau (M=1/1.5/2)"
          % (name, s[0], s[1], s[2], s[0] / 1.2, s[1] / 1.2, s[2] / 1.2))

print("\n== Step 3d: mass that makes each paired statement in the papers exact")
print("  Chae24 'gN <~ 1e-10 or s >~ 5 kau': M = %.3f (r = s), %.3f (r = 1.2 s)"
      % (mass_for(5, 1e-10), mass_for(6, 1e-10)))
print("  Chae24 'gN > 1e-9 or s < 2 kau':    M = %.3f (r = s), %.3f (r = 1.2 s)"
      % (mass_for(2, 1e-9), mass_for(2.4, 1e-9)))
print("  Chae24 's/rM >~ 0.7 or s >~ 5 kau': M = %.3f" % ((5e3 / 0.7 / r_m_au(1)) ** 2))
print("  Chae24 's/rM <~ 0.15 or s <~ 1 kau': M = %.3f" % ((1e3 / 0.15 / r_m_au(1)) ** 2))
print("  Chae24 's/rM = 1.6 <-> s ~ 11 kau for 1 Msun': 1.6 r_M(1) = %.2f kau" % (1.6 * r_m_au(1) / 1e3))
print("  Banik24 'rsky/rM down to 0.14' at 2 kAU: M = %.2f; 2 kAU / r_M(4.31) = %.3f"
      % ((2e3 / 0.14 / r_m_au(1)) ** 2, 2e3 / r_m_au(4.31)))
print("  Banik24 'r_M up to 14 kAU' for M = 4: r_M(4) = %.2f kau" % (r_m_au(4) / 1e3))
print("  Pittordis25 '~30 a0' at 1.25 kAU: M = %.2f; '0.2 a0' at 20 kAU: M = %.2f (r = s)"
      % (mass_for(1.25, 30 * A0), mass_for(20, 0.2 * A0)))
print("  Pittordis25 bins >= 7.07 kAU '<~ a0': max M with G M / s^2 <= a0 is %.2f; with G M / r^2 <= a0 at r = 1.2 s is %.2f"
      % (mass_for(10 / np.sqrt(2), A0), mass_for(1.2 * 10 / np.sqrt(2), A0)))
print("  Yoon25 'up to ~1e-11' at s = 50 kau: M = %.2f (r = s); gN(50 kau, 1 Msun) = %.3e (r = s), %.3e (r = 1.2 s)"
      % (mass_for(50, 1e-11), g_n(1, 50), g_n(1, 60)))
print("  Yoon25 'gN = 1e-11 <-> tens of kau for solar mass': r = %.2f kau" % s_at_g(1, 1e-11))

print("\n== Step 3e: common comparison at M = 1.5; G M / s^2 (projected) and G M / r^2 with r = 1.2 s")
m = 1.5
starts = [("Chae24 s/rM >~ 0.7", 0.7 * r_m_au(m) / 1e3), ("Chae24 s >~ 5 kau", 5.0),
          ("gN <~ 1e-10 (3D), r = 1.2 s", s_at_g(m, 1e-10) / 1.2),
          ("gN <~ 1e-10 (3D), r = s", s_at_g(m, 1e-10)),
          ("Pittordis25 rp >= 7.07", 10 / np.sqrt(2)), ("Banik24 lower 2", 2.0),
          ("Banik24 upper 30", 30.0), ("s = r_M", r_m_au(m) / 1e3)]
for name, s in starts:
    print("  %-30s s = %6.3f kau: GM/s^2 = %7.4f a0; GM/(1.2 s)^2 = %7.4f a0"
          % (name, s, g_n(m, s) / A0, g_n(m, 1.2 * s) / A0))
print("  max/min among Chae 0.7, Chae 5 kau, gN 1e-10, Pittordis 7.07:")
print("    with r = 1.2 s for the 3D cut: g ratio %.3f, s ratio %.3f" % (g_n(m, 5) / g_n(m, starts[2][1]), starts[2][1] / 5))
print("    with r = s for the 3D cut:     g ratio %.3f, s ratio %.3f" % (g_n(m, 5) / g_n(m, starts[3][1]), starts[3][1] / 5))

print("\n== Step 4: projection, r >= s so G M / s^2 >= G M / r^2")
# Isotropic orientation at fixed r: s = r sin(theta), cos(theta) uniform on [0, 1].
print("  fixed r, isotropic: median r/s = 1/sin(60 deg) = %.4f; <(s/r)^2> = 2/3 = %.4f" % (1 / np.sin(np.pi / 3), 2 / 3))
# Banik et al. Eq. 8: P(x) ~ x^-2.6 / sqrt(x^2 - 1), x = r/s >= 1, from prior P(r) ~ r^-1.6.
# Substitute x = cosh(t) to remove the endpoint singularity: P dt ~ cosh(t)^-2.6.
pdf_t = lambda t: np.cosh(t) ** -2.6
norm = integrate.quad(pdf_t, 0, np.inf)[0]
cdf_x = lambda x: integrate.quad(pdf_t, 0, np.arccosh(x))[0] / norm
quant = lambda p: optimize.brentq(lambda x: cdf_x(x) - p, 1.0, 1e6)
print("  Banik Eq.8: median x = r/s = %.4f; 16/84%% = %.4f / %.4f; 90%% = %.4f; 97.5%% = %.4f"
      % (quant(0.5), quant(0.16), quant(0.84), quant(0.9), quant(0.975)))
print("  Banik Eq.8: median gN(r)/gN(s) = %.4f; P(x <= 1.2) = %.4f" % (quant(0.5) ** -2, cdf_x(1.2)))
print("  Banik Eq.8: P(r > r_M | s/r_M = q) = P(x > 1/q):")
for q in (0.055, 0.14, 0.15, 0.2, 0.3, 0.5, 0.7, 0.8, 1.0):
    print("    q = %5.3f: %.4f" % (q, 1 - cdf_x(1 / q) if q < 1 else 1.0))

# Monte Carlo control: draw r ~ r^-1.6 on [0.01, 1000], isotropic orientation, keep s in [0.9, 1.1].
rng = np.random.default_rng(20261228)
n = 4_000_000
u = rng.random(n)
lo, hi, k = 0.01, 1000.0, -1.6
r = (lo ** (k + 1) + u * (hi ** (k + 1) - lo ** (k + 1))) ** (1 / (k + 1))
cos_t = rng.random(n)
s = r * np.sqrt(1 - cos_t ** 2)
sel = (s > 0.9) & (s < 1.1)
x = r[sel] / s[sel]
print("  MC control (seed 20261228, prior r^-1.6, s in [0.9,1.1], N = %d): median x = %.4f, P(x > 1/0.7) = %.4f"
      % (sel.sum(), np.median(x), np.mean(x > 1 / 0.7)))
# Negative control: a flat prior P(r) = const gives a different (wider) x distribution.
r2 = lo + rng.random(n) * (20.0 - lo)
s2 = r2 * np.sqrt(1 - rng.random(n) ** 2)
sel2 = (s2 > 0.9) & (s2 < 1.1)
x2 = r2[sel2] / s2[sel2]
print("  negative control (flat prior on [0.01, 20]): median x = %.4f, P(x > 1/0.7) = %.4f"
      % (np.median(x2), np.mean(x2 > 1 / 0.7)))
