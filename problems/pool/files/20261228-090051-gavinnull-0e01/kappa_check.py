# Independent arithmetic check of kappa_II = eps_th*sqrt(alpha'_Ib/alpha)
# from Hambye et al., PRD 100, 095018 (2019) [arXiv:1908.09864],
# Eqs. (3.10), (3.15), (3.18). No thermal effects, m_gamma' << m_DM assumed.
from mpmath import mp, mpf, sqrt

mp.dps = 30


def eps_th(m):                     # Eq. (3.10), m in GeV
    return mpf("4.1e-8") * sqrt(m)


def alpha_Ib(gs, gss):             # Eq. (3.15)
    return mpf("2.5e-13") * sqrt(sqrt(gs) * gss)


def kappa_II(m, gs, gss, alpha):   # Eq. (3.18)
    return eps_th(m) * sqrt(alpha_Ib(gs, gss) / alpha)


A_CODATA = 1 / mpf("137.035999084")
A_137 = 1 / mpf(137)

print("1) m_DM = 3 GeV, g* = g*S = 10.75")
for name, a in (("1/137.035999084", A_CODATA), ("1/137", A_137)):
    print("   alpha = %-16s kappa_II = %s" % (name, mp.nstr(kappa_II(3, 10.75, 10.75, a), 12)))

print("2) grid scan, g*, g*S in [10.75, 120], m_DM = 3 GeV, alpha = CODATA")
grid = [mpf("10.75") + k * mpf("0.25") for k in range(0, 438)]
kmin, arg = None, None
for gs in grid[::7]:
    for gss in grid[::7]:
        k = kappa_II(3, gs, gss, A_CODATA)
        if kmin is None or k < kmin:
            kmin, arg = k, (gs, gss)
print("   min kappa_II = %s at (g*, g*S) = (%s, %s)" % (mp.nstr(kmin, 12), arg[0], arg[1]))
print("   exponents: kappa ~ g*^(1/8) g*S^(1/4) (both > 0, so min at the corner)")

print("3) illustrative SM values near T = 3 GeV (not from the paper)")
for g in (61.75, 75.75):
    print("   g* = g*S = %-6s kappa_II = %s" % (g, mp.nstr(kappa_II(3, g, g, A_CODATA), 6)))

print("4) positive example: m = 9 GeV, g* = g*S = 81, alpha = 1/137")
k2 = kappa_II(9, 81, 81, A_137) ** 2
print("   kappa_II^2 = %s" % mp.nstr(k2, 15))

print("5) factor F = (sqrt(g*) g*S)^(1/2) needed to reproduce a target kappa_II")
base = kappa_II(3, 1, 1, A_CODATA)  # kappa_II with F = 1 (kappa ~ sqrt(F))
for target in ("1e-13", "3e-13"):
    F = (mpf(target) / base) ** 2
    g_equal = F ** (mpf(4) / 3)     # g* = g*S = g  =>  F = g^(3/4)
    print("   target %s: F = %s  (equal g would be %s)" % (target, mp.nstr(F, 6), mp.nstr(g_equal, 4)))
print("   F at g* = g*S = 10.75: %s" % mp.nstr(mpf("10.75") ** mpf("0.75"), 6))

print("6) negative control: g* = g*S = 1 (below domain) gives kappa_II = %s < 1e-12"
      % mp.nstr(base, 6))

print("7) further scan points, m_DM = 3 GeV, alpha = CODATA")
for g in (86.25, 106.75):
    k = kappa_II(3, g, g, A_CODATA)
    print("   g = %-6s kappa_II = %s  /1e-13 = %s  /3e-13 = %s"
          % (g, mp.nstr(k, 4), mp.nstr(k / mpf("1e-13"), 4), mp.nstr(k / mpf("3e-13"), 3)))
print("   m_DM = 100 GeV, g = 86.25: kappa_II = %s" % mp.nstr(kappa_II(100, 86.25, 86.25, A_CODATA), 4))

print("8) alpha 1/137.035999084 -> 1/128: kappa ratio = %s"
      % mp.nstr(kappa_II(3, 10.75, 10.75, 1 / mpf(128)) / kappa_II(3, 10.75, 10.75, A_CODATA), 10))
print("   eps_th ratio, Eq.(4.3)/Eq.(3.10) = 6/41 = %s; quoted 3.6e-14/3e-13 = %s"
      % (mp.nstr(mpf(6) / 41, 6), mp.nstr(mpf("3.6e-14") / mpf("3e-13"), 6)))

print("9) integer encoding: 42025*9*27*137 = %d; 42025*65535^3 = %d < 2^64: %s"
      % (42025 * 9 * 27 * 137, 42025 * 65535 ** 3, 42025 * 65535 ** 3 < 2 ** 64))
