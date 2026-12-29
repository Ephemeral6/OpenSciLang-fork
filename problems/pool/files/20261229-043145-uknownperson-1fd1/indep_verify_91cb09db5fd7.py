import base64, hashlib, json, math, time, urllib.request
from fractions import Fraction as F

t0 = time.perf_counter()

print("== 1. Live SHA-256 of kernel/hooke & kernel/hooke_io at dea53ea7 ==")
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)", "Accept": "application/vnd.github+json"}
for path in ["kernel/hooke/src/lib.rt", "kernel/hooke_io/core/src/lib.rt"]:
    u = f"https://api.github.com/repos/Ephemeral6/OpenSciLang/contents/{path}?ref=dea53ea7"
    j = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers=hdr), timeout=20).read())
    raw = base64.b64decode(j["content"])
    print(f"  {path}: {len(raw)} B | SHA-256: {hashlib.sha256(raw).hexdigest()}")

print("\n== 2. Regime 1A: Exact Rational Neo-Hookean Uniaxial Identities ==")
for eps_f in [F(-1,2), F(-3,10), F(-1,10), F(-1,20), F(-1,100), F(1,100), F(1,20), F(1,10), F(3,10), F(1,2)]:
    lam = 1 + eps_f
    s_rat = (1 + lam + lam**2) / (3 * lam**2)
    w_rat = (lam + 2) / (3 * lam)
    sec_rat = s_rat / w_rat
    print(f"  eps={float(eps_f)*100:+5.0f}% (lam={str(lam):>7s}): s/sH={str(s_rat):>11s} ({(float(s_rat)-1)*100:+9.4f}%), W/UH={str(w_rat):>7s} ({(float(w_rat)-1)*100:+8.4f}%), sec={str(sec_rat):>11s}")

def W_nh(lam): return F(1, 2) * (lam**2 + 2 / lam - 3)
print(f"  Double ext +10%->+20%: W(1.2)/W(1.1) = {W_nh(F(6,5))/W_nh(F(11,10))} ({float(W_nh(F(6,5))/W_nh(F(11,10))):.6f})")
print(f"  Double cmp -10%->-20%: W(0.8)/W(0.9) = {W_nh(F(4,5))/W_nh(F(9,10))} ({float(W_nh(F(4,5))/W_nh(F(9,10))):.6f})")
# Exact quadratic roots for (2 -/+ 3*delta)*lam^2 - lam - 1 = 0
for delta in [0.01, 0.05, 0.10]:
    # Tension (softening: s/sH = 1 - delta): (2 - 3*delta)*lam^2 - lam - 1 = 0
    a_t = 2.0 - 3.0 * delta
    lam_t = (1.0 + math.sqrt(1.0 + 4.0 * a_t)) / (2.0 * a_t)
    # Compression (stiffening: s/sH = 1 + delta): (2 + 3*delta)*lam^2 - lam - 1 = 0
    a_c = 2.0 + 3.0 * delta
    lam_c = (1.0 + math.sqrt(1.0 + 4.0 * a_c)) / (2.0 * a_c)
    assert abs((1 + lam_t + lam_t**2) / (3 * lam_t**2) - (1 - delta)) < 1e-12
    assert abs((1 + lam_c + lam_c**2) / (3 * lam_c**2) - (1 + delta)) < 1e-12
    print(f"  {int(delta*100):2d}% stress err: tension={(lam_t-1)*100:+.4f}%, compression={(lam_c-1)*100:+.4f}%")

print("\n== 3. Regime 1B: Coil-Bind Spring A ==")
d, D0, N, Ntot, G, E, H0 = 0.002, 0.020, 10, 12, 79.3e9, 207.0e9, 0.060
k0 = G * d**4 / (8.0 * N * D0**3)
H_sol = Ntot * d
x_bind = H0 - H_sol
F_bind = k0 * x_bind
C = D0 / d
Kw = (4*C - 1)/(4*C - 4) + 0.615/C
tau_bind = Kw * 8.0 * F_bind * D0 / (math.pi * d**3)
k_solid = E * (math.pi * D0 * d) / H_sol
F_01 = F_bind + k_solid * 0.0001
F_H01 = k0 * (x_bind + 0.0001)
print(f"  k0={k0:.2f} N/m, x_bind={x_bind*1000:.1f} mm, F_bind={F_bind:.2f} N, tau_Wahl={tau_bind/1e6:.1f} MPa")
print(f"  k_solid={k_solid:.4e} N/m (jump={k_solid/k0:.1f}x), at +0.1mm: F={F_01:.1f} vs Hooke {F_H01:.2f} N ({F_01/F_H01:.1f}x)")

print("\n== 4. Regime 2A/2B: Elastic-Plastic Hysteresis & Euler Buckling ==")
L, dm, Em, sig_y, Et = 1.0, 0.010, 200e9, 250e6, 2e9
A = math.pi * (dm / 2)**2
I = math.pi * dm**4 / 64.0
k = Em * A / L
alpha = Et / Em
xy = sig_y / Em * L
Fy = k * xy
print(f"  k={k:.2f} N/m, xy={xy*1000:.2f} mm, Fy={Fy:.2f} N, alpha={alpha}")
for m in [2, 5]:
    xm = m * xy
    Fep = Fy + alpha * k * (xm - xy)
    xres = (1.0 - alpha) * (xm - xy)
    Win = 0.5 * Fy * xy + 0.5 * (Fy + Fep) * (xm - xy)
    Wrec = 0.5 * Fep * (xm - xres)
    Wdiss = Win - Wrec
    print(f"  m={m} (xmax={xm*1000:.2f} mm): Fep={Fep:.2f} vs Hooke={k*xm:.2f} ({k*xm/Fep:.6f}x), xres={xres*1000:.4f} mm, Wdiss={Wdiss:.4f}/{Win:.4f} J ({Wdiss/Win*100:.4f}%)")
x_test = 0.00180
F_load = Fy + alpha * k * (x_test - xy)
F_unload = Fy + alpha * k * (2*xy - xy) - k * (2*xy - x_test)
print(f"  At x=1.80 mm: F_load={F_load:.2f} N, F_unload={F_unload:.2f} N (ratio={F_load/F_unload:.3f}x)")
Pcr = math.pi**2 * Em * I / L**2
xcr = Pcr / k
F_post = Pcr * (1.0 + 0.5 * (0.0005 - xcr) / L)
print(f"  Euler Pcr={Pcr:.3f} N ({Pcr/Fy*100:.4f}% of Fy), xcr={xcr*1000:.5f} mm; at x=0.50 mm: Hooke={k*0.0005:.2f} vs post={F_post:.2f} N ({k*0.0005/F_post:.3f}x)")

print("\n== 5. Regime 3A/3B: Surge Wave-Speed & Viscoelasticity ==")
kv, mv, Lv = 40000.0, 0.045, 0.050
cs = Lv * math.sqrt(kv / mv)
f1 = cs / (2 * Lv)
c_rod = math.sqrt(Em / 7850.0)
f1_rod = c_rod / (2 * L)
print(f"  Valve spring cs={cs:.3f} m/s, f1={f1:.2f} Hz | Steel rod c={c_rod:.2f} m/s, f1={f1_rod:.2f} Hz")
for err in [0.01, 0.05, 0.10]:
    th = math.acos(1.0 / (1.0 + err))
    frac = th / math.pi
    print(f"  {int(err*100):2d}% end mismatch: theta={th:.5f} rad ({frac*100:.3f}% f1): valve={frac*f1:.2f} Hz, rod={frac*f1_rod:.2f} Hz")
th100 = 2 * math.pi * 100.0 * Lv / cs
print(f"  Valve 100 Hz (theta={th100:.5f}): T0={th100/math.tan(th100):.4f}, TL={th100/math.sin(th100):.4f}, diff={abs(1-1/math.cos(th100))*100:.2f}%")
for name, th in [("0.49 pi", 0.49 * math.pi), ("0.95 pi", 0.95 * math.pi)]:
    print(f"  theta={name}: T0={th/math.tan(th):.4f}, TL={th/math.sin(th):.4f}, diff={abs(1-1/math.cos(th))*100:.2f}%")

# Kelvin-Voigt thresholds: sqrt(1+x^2) = 1+err
for err in [0.01, 0.10, 0.50]:
    wt = math.sqrt((1.0 + err)**2 - 1.0)
    print(f"  KV {int(err*100):2d}%: wt={wt:.6f}, delta={math.degrees(math.atan(wt)):.3f} deg, W_cyc/UH={2*math.pi*wt:.4f}")
# SLS r=1: |1 + i*x/(1+i*x)| = sqrt((1+4x^2)/(1+x^2)) = 1+err => 4x^2+1 = (1+err)^2*(1+x^2)
for err in [0.01, 0.10, 0.50]:
    c2 = (1.0 + err)**2
    wt = math.sqrt((c2 - 1.0) / (4.0 - c2))
    delta = math.degrees(math.atan(wt / (1.0 + 2.0 * wt**2)))
    print(f"  SLS(r=1) {int(err*100):2d}%: wt={wt:.6f}, delta={delta:.3f} deg")

print("\n== 6. Regime 4: Integer Kernel Bounds ==")
print(f"  65535^2={65535**2} < 2^32={2**32}; 65535^3={65535**3} < 2^64={2**64}")
print(f"  hooke_force_u32(6442, 65535)={6442*65535} vs x_yield=762 (ratio={65535/762:.1f}x)")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
