import base64, hashlib, json, math, time, urllib.request
from fractions import Fraction as F
import numpy as np

t0 = time.perf_counter()

print("== 1. Live SHA-256 of kernel/cooling & kernel/cooling_io at dea53ea7 ==")
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)", "Accept": "application/vnd.github+json"}
for path in ["kernel/cooling_io/core/src/lib.rt", "kernel/cooling/src/lib.rt"]:
    u = f"https://api.github.com/repos/Ephemeral6/OpenSciLang/contents/{path}?ref=dea53ea7"
    j = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers=hdr), timeout=20).read())
    raw = base64.b64decode(j["content"])
    print(f"  {path}: {len(raw)} B | SHA-256: {hashlib.sha256(raw).hexdigest()}")

print("\n== 2. Exact Closed-Form Radiative-Convective ODE vs RK4 (10 steps) ==")
sigma = 5.670374419e-8
eps = 0.85
Ta = 293.15
T0 = 1300.0
VA = 0.005
rho, cp = 7870.0, 450.0  # iron slab; check sensitivity to rho*cp cancelling in ratio drift!
dt_step = 100.0

def exact_time_rad_conv(T_start, T_end, h):
    kr = eps * sigma / (rho * cp * VA)
    lam = h / (eps * sigma * Ta**3)
    # P(u) = u^3 + u^2 + u + (1 + lam)
    coeffs = [1.0, 1.0, 1.0, 1.0 + lam]
    roots = np.roots(coeffs)
    ur = float(np.real([r for r in roots if abs(np.imag(r)) < 1e-10][0]))
    # Factor (u-1)(u-ur)((u-p)^2 + q^2)
    b = 1.0 + ur
    c = 1.0 + ur + ur**2
    p = -b / 2.0
    q = math.sqrt(c - p * p)
    # Partial fractions for 1 / [(u-1)(u-ur)((u-p)^2 + q^2)] = A/(u-1) + B/(u-ur) + (C(u-p)+D)/((u-p)^2+q^2)
    def Pval(u): return u**3 + u**2 + u + (1.0 + lam)
    A = 1.0 / Pval(1.0)
    B = 1.0 / ((ur - 1.0) * ((ur - p)**2 + q**2))
    # Solve C, D from two points u=0, u=2 or exact algebraic identities:
    # As u->inf: A + B + C = 0
    C = -(A + B)
    # At u=0: 1/((-1)(-ur)c) = -A + B/(-ur) + (-C*p + D)/c
    lhs0 = 1.0 / (ur * c)
    D = (lhs0 + A + B / ur) * c + C * p
    def F_anti(u):
        return A * math.log(u - 1.0) + B * math.log(abs(u - ur)) + 0.5 * C * math.log((u - p)**2 + q**2) + (D / q) * math.atan((u - p) / q)
    return -(F_anti(T_end / Ta) - F_anti(T_start / Ta)) / (kr * Ta**3)

def rk4_step(T, dt, h):
    kr = eps * sigma / (rho * cp * VA)
    kc = h / (rho * cp * VA)
    def f(x): return -kc * (x - Ta) - kr * (x**4 - Ta**4)
    k1 = f(T)
    k2 = f(T + 0.5 * dt * k1)
    k3 = f(T + 0.5 * dt * k2)
    k4 = f(T + dt * k3)
    return T + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)

for h in [0.0, 15.0, 40.0]:
    kr = eps * sigma / (rho * cp * VA)
    kc = h / (rho * cp * VA)
    keff0 = kc + kr * (T0**2 + Ta**2) * (T0 + Ta)
    keffa = kc + 4.0 * kr * Ta**3
    Ts = [T0]
    Tcur = T0
    max_t_err = 0.0
    sub = 2000  # dt = 0.05 s
    for step in range(1, 11):
        for _ in range(sub):
            Tcur = rk4_step(Tcur, dt_step / sub, h)
        Ts.append(Tcur)
        t_ex = exact_time_rad_conv(T0, Tcur, h)
        max_t_err = max(max_t_err, abs(t_ex - step * dt_step))
    dT = [t - Ta for t in Ts]
    rs = [dT[i+1] / dT[i] for i in range(10)]
    drops = [dT[i] - dT[i+1] for i in range(10)]
    drs = [drops[i+1] / drops[i] for i in range(9)]
    r_inf = math.exp(-keffa * dt_step)
    print(f"  h={h:4.1f}: k0/ka={keff0/keffa:.2f}x, r0={rs[0]:.5f}->r9={rs[9]:.5f} ({rs[9]/rs[0]:.3f}x, r_inf={r_inf:.5f}), dr0={drs[0]:.5f}->dr8={drs[8]:.5f}, max|t_ex-t|={max_t_err:.2e}s")

print("\n== 3. Pure-T^4 Diophantine Check & Power-Law Integer Witnesses ==")
hits = 0
for T0i in range(3, 151):
    for T1i in range(2, T0i):
        # T0^-3 + T2^-3 = 2 T1^-3 => T2^-3 = 2/T1^3 - 1/T0^3
        num = 2 * T0i**3 - T1i**3
        den = T0i**3 * T1i**3
        if num <= 0:
            continue
        # need den/num = T2^3
        if den % num != 0:
            continue
        q = den // num
        c = round(q ** (1.0 / 3.0))
        if c * c * c == q and 1 <= c < T1i:
            hits += 1
print(f"  Pure-T^4 exact integer triples (1 <= T2 < T1 < T0 <= 150): {hits} hits")

def classify(a, b, c):
    if b * b == a * c: return "Geo"
    if b * b < a * c: return "Rad"
    return "Sub"

turb = (1728, 216, 64, 27)
turb_d = (turb[0]-turb[1], turb[1]-turb[2], turb[2]-turb[3])
quad = (12, 6, 4, 3)
quad_d = (quad[0]-quad[1], quad[1]-quad[2], quad[2]-quad[3])
sub = (16, 9, 4, 1)
sub_d = (sub[0]-sub[1], sub[1]-sub[2], sub[2]-sub[3])
print(f"  p=4/3 {turb} drops={turb_d}: 3-pt={classify(*turb[:3])}, 4-pt={classify(*turb_d)}, 152^2={152**2} vs 1512*37={1512*37}")
print(f"  p=2   {quad} drops={quad_d}: 3-pt={classify(*quad[:3])}, 4-pt={classify(*quad_d)}")
print(f"  p=1/2 {sub} drops={sub_d}: 3-pt={classify(*sub[:3])}, 4-pt={classify(*sub_d)}, d4=0 exact")
for name, p_exp in [("Dulong-Petit p=1.233", 1.233), ("Laminar p=1.25", 1.25), ("Turbulent p=4/3", 4.0/3.0)]:
    at = 5.0
    rat = (1.0 + (p_exp - 1.0) * at) ** (-1.0 / (p_exp - 1.0)) / math.exp(-at)
    print(f"  {name:22s} at alpha*t=5: dT/exp(-at) = {rat:.2f}x")
for at in [1.0, 2.0]:
    val = max(0.0, 1.0 - 0.5 * at) ** 2 / math.exp(-at)
    print(f"  Sub-linear p=1/2       at alpha*t={at:.0f}: dT/exp(-at) = {val:.2f}x")

print("\n== 4. Slab vs Sphere Sturm-Liouville First-Mode Critical Biot Numbers ==")
def bisect_root(fn, lo, hi, tol=1e-14):
    flo, fhi = fn(lo), fn(hi)
    assert flo * fhi < 0, (lo, hi, flo, fhi)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        fmid = fn(mid)
        if fmid == 0 or hi - lo < tol:
            return mid
        if flo * fmid < 0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    return 0.5 * (lo + hi)

def mu1_slab(bi):
    return bisect_root(lambda m: m * math.tan(m) - bi, 1e-12, 0.5 * math.pi - 1e-12)

def mu1_sphere(bi_va):
    bi_r = 3.0 * bi_va
    return bisect_root(lambda m: m * math.cos(m) + (bi_r - 1.0) * math.sin(m), 1e-12, math.pi - 1e-12)

def err_slab(bi):
    m = mu1_slab(bi)
    return 1.0 - (m * m) / bi

def err_sph(bi_va):
    m = mu1_sphere(bi_va)
    return 1.0 - (m * m) / (9.0 * bi_va)

for target in [0.01, 0.05, 0.10]:
    b_sl = bisect_root(lambda b: err_slab(b) - target, 1e-6, 2.0)
    b_sp = bisect_root(lambda b: err_sph(b) - target, 1e-6, 2.0)
    print(f"  {int(target*100):2d}% rate err: slab Bi_VA={b_sl:.5f}, sphere Bi_VA={b_sp:.5f} (Bi_R={3*b_sp:.5f}), ratio={b_sl/b_sp:.3f}x")
print(f"  At Bi_VA=0.10: slab err={err_slab(0.10)*100:.2f}%, sphere err={err_sph(0.10)*100:.2f}% (Bi_R=0.30)")

print("\n== 5. Ambient Drift, Finite Bath, Stefan Arrest, & Discrete Semigroup ==")
# 4A drifting ambient (cooling): T_inst = [36, 20, 12, 8], raw drops = [16+4ln2, 8+4ln2, 4+4ln2]
beta = -4.0 * math.log(2.0)
rd = [16 - beta, 8 - beta, 4 - beta]
print(f"  4A raw drops={[round(x,4) for x in rd]}, middle^2={rd[1]**2:.4f} vs prod={rd[0]*rd[2]:.4f} (Rad={rd[1]**2 < rd[0]*rd[2]})")
# 4C Stefan number
print(f"  4C Water Ste={4186*20/333550:.4f}, t_arrest/tau={333550/(4186*20):.3f}, k_ice/k_liq={4186/2090:.3f}x")
print(f"  4C Tin   Ste={228*222/59200:.4f}, t_arrest/tau={59200/(228*222):.3f}")
# 5A floor degeneration & ceiling fixed points
def floor_seq(d0, p, q, steps):
    seq = [d0]
    for _ in range(steps):
        seq.append((p * seq[-1]) // q)
    return seq
print(f"  5A Floor (9/10) from 10: {floor_seq(10, 9, 10, 10)} (exact 10*(9/10)^10={10*(0.9**10):.4f})")
print(f"  5A Ceiling stalls: 9/10->{(10-1)//(10-9)}, 19/20->{(20-1)//(20-19)}, 99/100->{(100-1)//(100-99)}")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
