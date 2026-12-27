"""Independent check of Strader et al. 2025 (ApJ 980:124) luminosity conversions, mass function, mass ratio."""
import numpy as np
PC = 3.0856775814913673e18      # cm
G = 6.67430e-8                  # cgs
MSUN = 1.98840987e33            # g (IAU nominal GM/G)
GM_SUN = 1.3271244e26           # cgs
C = 2.99792458e10
OUT = []
def say(s): print(s); OUT.append(s)
def rnd(x, ulp): return (x - ulp / 2, x + ulp / 2)

def lum_check(name, F, Fulp, L, Lulp, d_kpc=5.4, geom=4*np.pi, unit=1e3*PC):
    fac = geom * (d_kpc * unit)**2
    Lc = F * fac
    Flo, Fhi = rnd(F, Fulp); Llo, Lhi = rnd(L, Lulp)
    ok = (Flo * fac <= Lhi) and (Fhi * fac >= Llo)
    # distance range compatible with both rounding intervals
    dlo = np.sqrt(Llo / (geom * Fhi)) / (1e3 * PC); dhi = np.sqrt(Lhi / (geom * Flo)) / (1e3 * PC)
    say(f"  {name:8s} F={F:.2e} -> L({d_kpc}kpc)={Lc:.4e}  printed {L:.2e}  ratio {Lc/L:.3f}  -> {'AGREE' if ok else 'DISAGREE'};"
        f" compatible d = {dlo:.3f}-{dhi:.3f} kpc")
    return ok, (dlo, dhi), Lc

say("=== 1. luminosities, d = 5.4 kpc")
say(f"  control: 4*pi*(1 kpc)^2 = {4*np.pi*(1e3*PC)**2:.4e} cm^2")
g_ok, g_d, Lg = lum_check("gamma", 3.4e-12, 0.1e-12, 1.2e34, 0.1e34)
s_ok, s_d, Ls = lum_check("Swift", 1.0e-13, 0.1e-13, 1.3e32, 0.1e32)
x_ok, x_d, Lx = lum_check("XMM", 4.0e-14, 0.1e-14, 5.2e31, 0.1e31)
lo, hi = max(s_d[0], x_d[0]), min(s_d[1], x_d[1])
say(f"=== 2. common distance for both X-ray rows: {lo:.3f}-{hi:.3f} kpc (empty={lo>hi})")
for d in (5.4, 5.36, 5.7, 3.1, 1.9):
    say(f"    d={d:4.2f} kpc inside common X-ray range: {lo <= d <= hi}; inside gamma range {g_d[0]:.2f}-{g_d[1]:.2f}: {g_d[0] <= d <= g_d[1]}")
say(f"  ratio L(5.4)/printed: Swift {Ls/1.3e32:.3f}, XMM {Lx/5.2e31:.3f}; (5.4/d)^2 = that ratio at d = {5.4/np.sqrt(Lx/5.2e31):.3f} kpc")

say("\n=== negative controls (error injection) on the gamma row")
lum_check("gamma2pi", 3.4e-12, 0.1e-12, 1.2e34, 0.1e34, geom=2*np.pi)
lum_check("gammapc", 3.4e-12, 0.1e-12, 1.2e34, 0.1e34, unit=PC)

say("\n=== 3. mass function f(M1) = P K2^3 / (2 pi G)")
P = 10.26506 * 86400
for K in (79.7, 80.0, 80.3):
    f = P * (K * 1e5)**3 / (2 * np.pi * GM_SUN)
    say(f"  K2={K:5.1f} km/s -> f = {f:.4f} Msun")
flo = P * (79.95e5)**3 / (2 * np.pi * GM_SUN)
fhi = P * (80.05e5)**3 / (2 * np.pi * GM_SUN)
say(f"  printed 0.543 +- 0.007; K2 last-digit interval [79.95,80.05] -> f in [{flo:.5f},{fhi:.5f}]; printed 0.543 -> [0.5425,0.5435)")
say(f"  K2 that gives exactly 0.5430: {80.0*(0.543/(P*(80e5)**3/(2*np.pi*GM_SUN)))**(1/3):.3f} km/s")

say("\n=== 4. mass ratio q = K1/K2, K1 = 2 pi a1 sin i / P")
def q(asini, K2, Pd=10.26506, c=C):
    return 2 * np.pi * asini * c / (Pd * 86400) / (K2 * 1e5)
q0 = q(6.835, 80.0)
qs = [q(a, k) for a in (6.8345, 6.8355) for k in (79.95, 80.05)]
qsig = q0 * np.hypot(0.3 / 80.0, 0.003 / 6.835)
say(f"  K1 = {2*np.pi*6.835*C/(10.26506*86400)/1e5:.4f} km/s; q = {q0:.5f} +- {qsig:.5f} (1 sigma from K2, a sin i)")
say(f"  q range from last-digit rounding of K2, a sin i: {min(qs):.5f}-{max(qs):.5f}; printed 0.182(1) i.e. [0.1815,0.1825)")
qok = max(qs) >= 0.1815 and min(qs) < 0.1825
say(f"  rounding-compatible with 0.182: {qok}; within printed 1-sigma (0.181-0.183): {0.181 <= q0 <= 0.183}")
say(f"  negative control (a sin i used as cm, c dropped): q = {q(6.835, 80.0, c=1.0):.3e} -> DISAGREE")

say("\n=== 5. J1417 / J1947 X-ray luminosity ratio")
say(f"  printed Table 2: 10.0/0.52 = {10.0/0.52:.1f}; with XMM recomputed at 5.4 kpc: 10.0/{Lx/1e32:.3f} = {10.0/(Lx/1e32):.1f}")
say("\n=== 6. J1417 column of Table 2 (flux from Swihart et al. 2018, arXiv:1808.07101 Table 1: 8.75 +- 0.44 e-13, 1-10 keV unabsorbed; LC distance 3.1 kpc)")
lum_check("J1417a", 8.75e-13, 0.01e-13, 1.0e33, 0.1e33, d_kpc=3.1)   # vs Swihart's own printed 1.0e33
lum_check("J1417b", 8.75e-13, 0.01e-13, 10.0e32, 0.1e32, d_kpc=3.1)  # vs Table 2 '10.0' read as 3 significant digits
say("  (printed Table 2 J1417 L_X = 10.0e32 at the J1417 LC distance 3.1 kpc)")
say(f"  ratio J1417/J1947 with both at their own LC distance: {4*np.pi*(3.1e3*PC)**2*8.75e-13 / Lx:.1f}")
open("check_psr_output.txt", "w", encoding="utf-8").write("\n".join(OUT) + "\n")
