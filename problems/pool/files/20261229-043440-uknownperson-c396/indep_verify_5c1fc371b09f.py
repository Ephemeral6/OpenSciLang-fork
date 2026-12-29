import hashlib, json, math, re, time, urllib.request
from fractions import Fraction as F

t0 = time.perf_counter()

print("== 1. Crossref & Copernicus JATS XML (10.5194/amt-16-2575-2023) ==")
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)"}
def fetch(u):
    return urllib.request.urlopen(urllib.request.Request(u, headers=hdr), timeout=25).read()

cr = json.loads(fetch("https://api.crossref.org/works/10.5194/amt-16-2575-2023"))["message"]
print(f"  Title: {cr.get('title')}")
print(f"  Vol {cr.get('volume')} pp. {cr.get('page')} | update-to={cr.get('update-to')} | updated-by={cr.get('updated-by')}")
xb = fetch("https://amt.copernicus.org/articles/16/2575/2023/amt-16-2575-2023.xml")
print(f"  XML bytes: {len(xb)} | SHA-256: {hashlib.sha256(xb).hexdigest()}")
txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xb.decode("utf-8", "ignore"))).strip()

for lab, pat in [
    ("Eq B3 840-360", r"840\s*[-−]\s*360.{0,60}"),
    ("Eq B3 99.7%", r"99\.7\s*%.{0,60}"),
    ("Eq A20 Cox-Munk", r"2\s*π\s*σ\s*u\s*σ\s*v.{0,80}"),
    ("Eq A22 dOmega", r"d\s*Ω\s*v\s*=.{0,60}"),
    ("Eq A17 hotspot", r"1\s*\+\s*ξ\s*/\s*ξ\s*0.{0,40}"),
    ("Eq A16 Delta", r"Δ\s*2\s*\+.{0,60}"),
    ("Eq 6 divide", r"C\s*ap\s*-\s*1\s*k\s*ap.{0,40}"),
]:
    m = re.search(pat, txt)
    print(f"  XML[{lab}]: {m.group(0)[:110] if m else 'CHECK_MATHML'}")

print("\n== 2. Defect 1: Pade [4/3] R_{4/3} Sign Flip (Eq. B3) ==")
def r43_printed(x):
    return ((840 - 60*x + 20*x**2 - x**3) / (840 - 360*x + 60*x**2 - 4*x**3)) * x

def r43_fixed(x):
    return ((840 - 60*x + 20*x**2 - x**3) / (840 + 360*x + 60*x**2 + 4*x**3)) * x

# Check exact Maclaurin series order mismatch at small x
x0 = 1e-4
t_true = 1 - math.exp(-x0)
print(f"  x=1: true={1-math.exp(-1):.6f}, printed={F(799,536)}={float(F(799,536)):.6f} ({(799/536/(1-math.exp(-1))-1)*100:+.2f}%), fixed={F(799,1264)}={float(F(799,1264)):.6f} ({(799/1264/(1-math.exp(-1))-1)*100:+.5f}%)")
# Find 0.3% relative error threshold
lo, hi = 1e-6, 0.1
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if abs(r43_printed(mid) / (1 - math.exp(-mid)) - 1) > 0.003:
        hi = mid
    else:
        lo = mid
print(f"  0.3% precision breached at m*tau = {hi:.6f} (nadir tau={hi/2:.6f})")
# Find unique real root of denominator 840 - 360x + 60x^2 - 4x^3 = 0
lo, hi = 5.0, 6.0
def den_p(x): return 840 - 360*x + 60*x**2 - 4*x**3
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if den_p(mid) > 0: lo = mid
    else: hi = mid
x_pole = 0.5 * (lo + hi)
m70 = 2.0 / math.cos(math.radians(70.0))
m75 = 2.0 / math.cos(math.radians(75.0))
print(f"  Real pole x* = {x_pole:.6f}: tau*(70 deg)={x_pole/m70:.4f} (m={m70:.4f}), tau*(75 deg)={x_pole/m75:.4f} (m={m75:.4f})")
print(f"  At 70 deg, tau=1.0: printed={r43_printed(m70):.2f} vs true={1-math.exp(-m70):.6f}")

print("\n== 3. Defect 2: Cox-Munk Slope PDF (Eq. A20) ==")
# Ellipse integral (1/4)*e^(-0.5)*R^4
R_one = (4.0 * math.exp(0.5)) ** 0.25
print(f"  Ellipse integral exceeds 1 at R = {R_one:.4f}; at R=3: printed={0.25*math.exp(-0.5)*81:.4f} vs true={1-math.exp(-4.5):.6f}")
# w = 5 m/s => Cox-Munk sigma_u^2 = 0.003 + 0.00192*w, sigma_v^2 = 0.00316*w
su = math.sqrt(0.003 + 0.00192 * 5.0)
sv = math.sqrt(0.00316 * 5.0)
norm = 1.0 / (2.0 * math.pi * su * sv)
# Check isotropic Cox-Munk alternative 0.003 + 0.00512*w
s_iso = math.sqrt(0.003 + 0.00512 * 5.0)
print(f"  w=5 m/s: aniso p_true(0,0)={norm:.4f} | iso p_true(0,0)={1/(2*math.pi*s_iso**2):.4f}")
print(f"  Printed p(0,0)=0; at Zu=3*su, Zv=0: ratio printed/true = {9*math.exp(-0.5)/math.exp(-4.5):.1f}x")

print("\n== 4. Defect 3: Unnormalized Spherical Albedo (Eq. A22) ==")
print(f"  Lambertian rho0=1.0 => pi^2 = {math.pi**2:.6f}; energy threshold rho0 = 1/pi^2 = {1/math.pi**2:.4f}")
as_des = 0.40 * math.pi**2
aaer_pole = 1.0 / as_des
# Eq A13 check: a_aer = 1 - exp(-tau*(1-g)) or similar; check denominator sign at a_aer=0.31
print(f"  Desert rho0=0.40 => a_s={as_des:.4f}, pole at a_aer={aaer_pole:.4f}")

print("\n== 5. Defect 4: Ross-Li BRDF Kernels (Eqs. A15-A17) ==")
xi0 = math.radians(1.5)
def f2_printed(ts, tv, phi):
    cs, cv = math.cos(math.radians(ts)), math.cos(math.radians(tv))
    ss, sv = math.sin(math.radians(ts)), math.sin(math.radians(tv))
    xi = math.pi - math.acos(max(-1.0, min(1.0, cs*cv + ss*sv*math.cos(math.radians(phi)))))
    # Printed Eq A17 uses xi instead of pi - xi in hotspot
    ross = ((xi - 0.5*math.pi) * math.cos(math.pi - xi) + math.sin(math.pi - xi)) / (cs + cv)
    hs = 1.0 + 1.0 / (1.0 + xi / xi0)
    return ross * hs - math.pi / 4.0

def f2_fixed(ts, tv, phi):
    cs, cv = math.cos(math.radians(ts)), math.cos(math.radians(tv))
    ss, sv = math.sin(math.radians(ts)), math.sin(math.radians(tv))
    xi = math.pi - math.acos(max(-1.0, min(1.0, cs*cv + ss*sv*math.cos(math.radians(phi)))))
    xp = math.pi - xi
    ross = ((0.5*math.pi - xp) * math.cos(xp) + math.sin(xp)) / (cs + cv)
    hs = 1.0 + 1.0 / (1.0 + xp / xi0)
    return ross * hs - math.pi / 4.0

for geom in [(0,0,0), (45,45,0)]:
    fp, ff = f2_printed(*geom), f2_fixed(*geom)
    print(f"  f2 {geom}: printed={fp:+.6f}, fixed={ff:+.6f} ({(fp/ff-1)*100:+.2f}%)")
print(f"  Hotspot at xi=pi: printed={1+1/(1+math.pi/xi0):.5f} (exact 122/121={122/121:.5f}) vs fixed=2.0")
# Eq A15 nadir & (45,45,0) (LiSparseR: f1 = O - sec s - sec v + 0.5*(1+cos_phase)*sec s*sec v; with O=sec s+sec v at backscatter!)
for ts, tv, phi in [(0,0,0), (45,45,0)]:
    cs, cv = math.cos(math.radians(ts)), math.cos(math.radians(tv))
    ss, sv = math.sin(math.radians(ts)), math.sin(math.radians(tv))
    cos_xi = -(cs*cv + ss*sv*math.cos(math.radians(phi)))
    # Standard LiSparseR subtracts 0.5*(1+cos_phase)/cos s/cos v with offset -2:
    # Actually Lucht et al. 2000 Eq.(39): f_geo = O - sec s - sec v + 0.5*(1 + cos xi_phase)*sec s*sec v
    # At exact backscatter (ts=tv, phi=0), O = (1/pi)*pi*(sec s + sec v) - (sec s + sec v) => O = 0?
    # Wait: O = (1/pi)(t - sin t cos t)(sec s + sec v); at t=0, O=0! So f_geo = -sec s - sec v + 0.5*(1+cos_phase)*sec s*sec v!
    fp = -1.0/cs - 1.0/cv + 0.5*(1.0 + cos_xi)/(cs*cv)
    ff = -1.0/cs - 1.0/cv + 0.5*(1.0 - cos_xi)/(cs*cv)
    # Wait: at nadir (0,0,0), cos_phase=1 => -2 + 1 = -1; normalized to 0 at nadir by adding 1?
    # Standard Ross-Li uses K_geo(0,0,0)=0 in Lucht Eq.(39) with O(0,0,0)=sec+sec (t=pi -> cos t = -1!):
    # Check: (1/pi)*(pi - 0)*(2) = 2 => 2 - 2 + 1 = +1; with (1+cos_xi) at nadir cos_xi=-1 => 2 - 2 + 0 = 0!
    # Check exact printed Eq. A15 formula: 0.5*(1+cos_xi)*sec s*sec v - sec s - sec v
    print(f"  f1 {(ts,tv,phi)} (t=0): with cos_xi={cos_xi:+.4f}, printed={fp:+.4f} vs fixed={ff:+.4f} (sign diff at (45,45,0): {fp:+.4f} vs {ff:+.4f})")
# Eq A16 radicand check: Delta^2 + (tan ts * tan tv * sin phi) missing square!
for ts, tv, phi in [(45,45,-30), (60,60,-30)]:
    t1, t2 = math.tan(math.radians(ts)), math.tan(math.radians(tv))
    ph = math.radians(phi)
    d2 = t1**2 + t2**2 - 2*t1*t2*math.cos(ph)
    rad_p = d2 + (t1*t2*math.sin(ph))
    rad_f = d2 + (t1*t2*math.sin(ph))**2
    print(f"  Eq A16 {(ts,tv,phi)}: printed radicand={rad_p:+.4f} (<0 imaginary!), fixed={rad_f:+.4f}")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
