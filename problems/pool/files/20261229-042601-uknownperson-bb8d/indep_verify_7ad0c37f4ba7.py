import base64, hashlib, json, math, time, urllib.request
from fractions import Fraction as F

t0 = time.perf_counter()

print("== 1. Live SHA-256 of kernel/kepler & kernel/kepler_io at dea53ea7 ==")
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)", "Accept": "application/vnd.github+json"}
for path in ["kernel/kepler/src/lib.rt", "kernel/kepler_io/core/src/lib.rt"]:
    u = f"https://api.github.com/repos/Ephemeral6/OpenSciLang/contents/{path}?ref=dea53ea7"
    j = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers=hdr), timeout=20).read())
    raw = base64.b64decode(j["content"])
    print(f"  {path}: {len(raw)} B | SHA-256: {hashlib.sha256(raw).hexdigest()}")

# Exact mirrors from kernel/kepler/src/lib.rt & kernel/kepler_io/core/src/lib.rt
def safe_k(t1, a1, t2, a2):
    return 0 < t1 <= 3300 and 0 < t2 <= 3300 and 0 < a1 <= 1900 and 0 < a2 <= 1900

def safe_io(t1, a1, t2, a2):
    return 0 < t1 <= 3300 and 0 < t2 <= 3300 and 0 < a1 <= 2000 and 0 < a2 <= 2000

def tol_k(t1, a1, t2, a2):
    if not safe_k(t1, a1, t2, a2):
        return False
    c1, c2 = t1 * t1 * a2**3, t2 * t2 * a1**3
    return 199 * c1 <= 200 * c2 <= 201 * c1

def flags_io(t1, a1, t2, a2):
    if not safe_io(t1, a1, t2, a2):
        return 0
    c1, c2 = t1 * t1 * a2**3, t2 * t2 * a1**3
    f = 1
    if c1 == c2: f |= 2
    if 199 * c1 <= 200 * c2 <= 201 * c1: f |= 4
    if 99 * c1 <= 100 * c2 <= 101 * c1: f |= 8
    if c1 < c2: f |= 16
    if c2 < c1: f |= 32
    if a1 >= 1626 or a2 >= 1626: f |= 64
    return f

print("\n== 2. Exact Two-Body Finite-Mass Thresholds & Earth-Moon Real vs Ideal ==")
for D in (200, 100):
    print(f"  D={D} ({100/D:.2f}%): fwd q > {F(1, D-1)} ({float(F(1,D-1)):.7f}), rev q > {F(1, D)} ({float(F(1,D)):.7f})")

q_jup = 1.0 / 1047.3486
q_moon = 1.0 / 81.300568
dk_jup = 1.0 / (1.0 + q_jup) - 1.0
dk_moon_2b = 1.0 / (1.0 + q_moon) - 1.0
# Observed sidereal month comparison (Earth GM_E = 398600.4355 km^3/s^2, a_Moon = 384400 km, T_sid = 27.321661 d)
GM_E = 398600.4355
a_moon = 384400.0
K0_E = 4.0 * math.pi**2 / GM_E
T_sid_s = 27.321661 * 86400.0
K_moon_obs = T_sid_s**2 / (a_moon**3)
dk_moon_obs = K_moon_obs / K0_E - 1.0
K_moon_2b = K0_E / (1.0 + q_moon)
solar_pert = K_moon_obs / K_moon_2b - 1.0
print(f"  Jupiter-Sun: dK/K0 = {dk_jup*1e6:.2f} ppm ({dk_jup*100:.4f}%), ratio to 0.50% = {0.005/abs(dk_jup):.2f}x")
print(f"  Earth-Moon ideal 2-body:  dK/K0 = {dk_moon_2b*100:.4f}% ({abs(dk_moon_2b)/0.005:.2f}x of 0.50%, {abs(dk_moon_2b)/0.01:.2f}x of 1.00%)")
print(f"  Earth-Moon observed T_sid=27.321661d (a=384400 km): dK/K0 = {dk_moon_obs*100:.4f}% (Sun perturbation ~ {solar_pert*100:+.3f}% vs ideal 2-body)")
print(f"  Witnesses: EM (1067,500,3000,1000) tol_k={tol_k(1067,500,3000,1000)} flags={hex(flags_io(1067,500,3000,1000))}")
print(f"             eq-mass (2828,1000,2000,1000) tol_k={tol_k(2828,1000,2000,1000)} flags={hex(flags_io(2828,1000,2000,1000))}")

# Other regimes
for name, q in [("Sirius A-B", 1.018/2.063), ("PSR B1913+16", 1.3886/1.4398), ("Equal-mass", 1.0)]:
    print(f"  {name:14s}: q={q:.5f}, K/K0={1/(1+q):.6f}, dK/K0={(1/(1+q)-1)*100:+.3f}%")

print("\n== 3. Exact Schwarzschild Circular Orbits & 1PN Precession ==")
for r_rs in [300.0, 150.0, 10.0, 4.0, 3.0, 2.0, 1.51]:
    u = 1.0 / (2.0 * r_rs)
    k_prop = 1.0 - 3.0 * u
    k_harm = (1.0 - u) ** (-3)
    k_rad = (1.0 / (1.0 - 6.0 * u)) if r_rs > 3.0 else float("inf")
    print(f"  r={r_rs:5.2f} r_s: K_prop/KN={k_prop:.6f} ({(k_prop-1)*100:+.3f}%), K_harm/KN={k_harm:.6f}, K_r/KN={k_rad:.4f}")
print(f"  ISCO witness (283,250,3000,1000): K2/K1={(3000**2*250**3)/(283**2*1000**3):.4f}, tol_k={tol_k(283,250,3000,1000)}, flags={hex(flags_io(283,250,3000,1000))}")

# 1PN Mercury precession
c = 299792458.0
AU = 1.495978707e11
GM_sun = 1.3271244004193938e20
a_m, e_m = 0.38709893 * AU, 0.20563069
dw_m = 6.0 * math.pi * GM_sun / (a_m * c**2 * (1.0 - e_m**2))
T_m_yr = 2.0 * math.pi * math.sqrt(a_m**3 / GM_sun) / (365.25 * 86400.0)
dw_m_arcsec_c = dw_m * (180.0 / math.pi) * 3600.0 * (100.0 / T_m_yr)
print(f"  Mercury 1PN: {dw_m_arcsec_c:.3f}\"/century ({dw_m*180/math.pi*3600:.4f}\"/orbit)")

print("\n== 4. Quadrupole J2 & Milky Way Flat Rotation Curve ==")
i0_deg = math.degrees(math.acos(1.0 / math.sqrt(7.0)))
print(f"  King-Hele zero-crossing inclination i0 = {i0_deg:.2f} deg")
J2_E, R_E = 1.08262668e-3, 6378.137
for name, r, inc_deg in [("Eq LEO h=420", 6798.14, 0.0), ("ISS h=420", 6797.14, 51.6), ("SSO h=600", 6976.59, 97.8), ("GPS", 26559.72, 55.0)]:
    if inc_deg == 0.0:
        dk = 1.0 / (1.0 + 1.5 * J2_E * (R_E / r) ** 2) - 1.0
    else:
        inc = math.radians(inc_deg)
        dk = 0.75 * J2_E * (R_E / r) ** 2 * (1.0 - 7.0 * math.cos(inc) ** 2)
    print(f"  Earth {name:12s}: analytic dK/K = {dk*1e6:+.1f} ppm")

J2_J, R_J = 1.469562e-2, 71492.0
d_met = 1.0 / (1.0 + 1.5 * J2_J * (R_J / 128000.0) ** 2)
d_io = 1.0 / (1.0 + 1.5 * J2_J * (R_J / 421700.0) ** 2)
d_cal = 1.0 / (1.0 + 1.5 * J2_J * (R_J / 1882700.0) ** 2)
print(f"  Jupiter Metis vs Callisto: {(d_met/d_cal-1)*100:+.4f}% | vs Io: {(d_met/d_io-1)*100:+.4f}%")
print(f"  Metis-Io witness pure (552,512,3300,1687) tol_k={tol_k(552,512,3300,1687)} | J2 (550,512,3300,1687) tol_k={tol_k(550,512,3300,1687)}")

J2_S, R_S = 1.629071e-2, 60268.0
print(f"  Saturn r=90000 km: dK/K = {(1.0/(1.0+1.5*J2_S*(R_S/90000.0)**2)-1)*100:+.4f}%")

# Flat rotation curve v0 = 220 km/s
v0_kpc_myr = 220.0 * 1.022712165e-3  # km/s -> kpc/Myr
for r_kpc in [3.0, 8.2, 30.0]:
    T_myr = 2.0 * math.pi * r_kpc / v0_kpc_myr
    K_flat = T_myr**2 / r_kpc**3
    print(f"  MW flat r={r_kpc:4.1f} kpc: T={T_myr:.2f} Myr, K={K_flat:.3f} Myr^2/kpc^3")
print(f"  Flat witness (300,150,3000,1500): flags={hex(flags_io(300,150,3000,1500))}")

print("\n== 5. Kernel Structural Law Collapse & Overflow Bounds ==")
for w in [(3300,1899,3299,1900), (3300,1898,3298,1900), (3300,1899,3295,1900), (3277,681,3276,682)]:
    fwd = tol_k(*w)
    rev = tol_k(w[2], w[3], w[0], w[1])
    k_rat = (w[2]**2 * w[1]**3) / (w[0]**2 * w[3]**3)
    print(f"  Mono inversion {w}: K2/K1={k_rat:.6f}, fwd={fwd}, rev={rev}")

o1, o2, o3 = (201, 201), (200, 200), (257, 236)
print(f"  2-hop non-transitivity: (O1,O2)={tol_k(*o1,*o2)}, (O2,O3)={tol_k(*o2,*o3)}, (O1,O3) tol_k={tol_k(*o1,*o3)}, flags={hex(flags_io(*o1,*o3))}, K3/K1={F(o3[0]**2*o1[1]**3, o1[0]**2*o3[1]**3)}={float(F(o3[0]**2*o1[1]**3, o1[0]**2*o3[1]**3)):.7f}")
print(f"  Power-law blindness: flat(1000,1000,1005,1005)={tol_k(1000,1000,1005,1005)}, T2~a4(1000,1000,1010,1005)={tol_k(1000,1000,1010,1005)}, const(1000,1000,1000,1001)={tol_k(1000,1000,1000,1001)}")
print(f"  u32 cube boundary: 1625^3={1625**3} <= {2**32-1} < 1626^3={1626**3}")
print(f"  u64 bounds: kepler max={201*3300**2*1900**3} < 2^64-1={2**64-1}; kepler_io max={201*3300**2*2000**3} < 2^64-1")
print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
