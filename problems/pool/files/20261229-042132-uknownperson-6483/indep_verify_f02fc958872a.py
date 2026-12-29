import hashlib, json, math, re, time, urllib.request
from fractions import Fraction as F
import numpy as np

t0 = time.perf_counter()

print("== 1. AMT 19, 421-436 (2026) JATS XML Provenance & Exact Clauses ==")
headers = {"User-Agent": "Mozilla/5.0 (OpenSciLang research verifier)"}
cr = json.loads(urllib.request.urlopen(urllib.request.Request("https://api.crossref.org/works/10.5194/amt-19-421-2026", headers=headers), timeout=25).read())["message"]
print(f"  Crossref update-to={cr.get('update-to')} | updated-by={cr.get('updated-by')}")
xb = urllib.request.urlopen(urllib.request.Request("https://amt.copernicus.org/articles/19/421/2026/amt-19-421-2026.xml", headers=headers), timeout=25).read()
print(f"  XML bytes: {len(xb)} | SHA-256: {hashlib.sha256(xb).hexdigest()}")
p = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xb.decode("utf-8", "ignore"))).strip()

clauses = [
    ("Sect 3.2 script claim", "script used to generate this database is available in Section data and code."),
    ("Data availability repo", "available upon request from the corresponding author."),
    ("Eq 14 update", "x n + 1 = x n + G ( y obs - f ( x n ; θ ) )"),
    ("App A1 update", "x i + 1 = x i + G y - F ( x i )"),
    ("A55 misquote", "insoluble aerosols ( A 55 = 0.89)"),
    ("DoF 3.75 claim", "given by trace ( A ) , is 3.75"),
    ("App A2 DOFS 1.96", "DOFS of 1.96"),
    ("Sect 3.5 random 1500", "1500 cases are randomly selected (15 % of the full 10 000-sample dataset"),
    ("Fig 4 0.5 um", "(0.5, 0.55, 0.675, 0.87, 1.02, 1.558, and 2.192 µ m )"),
    ("App A1 8 bands", "AOD ( λ 8 )"),
    ("Normalized 0.1 at 440", "normalized to an AOD of 0.1 at 440 nm"),
    ("Ny-Alesund 11.5E", "78.9° N, 11.5° E"),
    ("Ny-Alesund 11.9E", "78.9° N, 11.9° E"),
]
for lab, s in clauses:
    print(f"  [{lab}]: {'FOUND' if s in p else 'MISS'}")

print("\n== 2. Finding 1: OEM Gauss-Newton Update (Eq. 14 & App A1) vs Rodgers Eq. 5.8 ==")
# Exact 1D rational counterexample: k=1, Sy=1, Sa=4, xa=0, y=1
k, sy, sa, xa, y = F(1), F(1), F(4), F(0), F(1)
G_1d = (k * k / sy + F(1) / sa) ** -1 * (k / sy)
A_1d = G_1d * k
x_map = xa + G_1d * (y - k * xa)
x_n = xa
seq = [x_n]
for _ in range(5):
    x_n = x_n + G_1d * (y - k * x_n)
    seq.append(x_n)
print(f"  1D rational (k=1, Sy=1, Sa=4, xa=0, y=1): G={G_1d}, A={A_1d}, x_MAP={x_map}")
print(f"  Eq.(14) iterates x_0..x_5 = {[str(v) for v in seq]} -> limit 1 (x_MLE != x_MAP)")
assert seq[1] == F(4, 5) and seq[2] == F(24, 25) and seq[5] == F(1) - F(1, 5) ** 5

# 5D linear test constructed from printed A_MAIN (p. 429) with Sa = 0.01 I
A_MAIN = np.array([
    [ 0.85, -0.00,  0.15, -0.01, -0.03],
    [-0.00,  0.89,  0.18, -0.05, -0.03],
    [ 0.15,  0.18,  0.27,  0.23,  0.15],
    [-0.01, -0.05,  0.23,  0.86,  0.00],
    [-0.03, -0.03,  0.15,  0.00,  0.83],
], dtype=float)
A_APPX = np.array([
    [ 0.68, -0.27, -0.07, -0.18, -0.16],
    [-0.27,  0.55,  0.02, -0.29, -0.01],
    [-0.07,  0.02,  0.01,  0.02,  0.01],
    [-0.18, -0.29,  0.02,  0.51, -0.06],
    [-0.16, -0.01,  0.01, -0.06,  0.21],
], dtype=float)

assert np.allclose(A_MAIN, A_MAIN.T) and np.allclose(A_APPX, A_APPX.T)
evals_main = np.linalg.eigvalsh(A_MAIN)
evals_appx = np.linalg.eigvalsh(A_APPX)
print(f"  A_MAIN trace = {np.trace(A_MAIN):.4f} (text quotes 3.75, A55=0.89 vs printed A55=0.83)")
print(f"  A_MAIN diag = {np.diag(A_MAIN).tolist()} | eigvals = {np.round(evals_main, 6).tolist()}")
print(f"  A_MAIN row sums = {np.round(A_MAIN.sum(axis=1), 4).tolist()} (non-zero => off-simplex leakage!)")
print(f"  A_APPX trace = {np.trace(A_APPX):.4f} (text quotes DOFS=1.96)")
print(f"  A_APPX row sums = {np.round(A_APPX.sum(axis=1), 4).tolist()} (near-zero simplex constraint)")
print(f"  A_APPX eigvals = {np.round(evals_appx, 6).tolist()} (Weyl 2-dp bound: 5*0.005={5*0.005:.3f})")

# Check 5D fixed point drift with H = (I - A_MAIN)^-1 A_MAIN
sa2 = 0.01
H = np.linalg.solve(np.eye(5) - A_MAIN, A_MAIN)
# Note A_MAIN has one eigenvalue > 1? Check first!
print(f"  H symmetric? {np.allclose(H, H.T)} | H eigvals = {np.round(np.linalg.eigvalsh(H), 4).tolist()}")
if np.all(evals_main < 1.0):
    xa_v = np.zeros(5)
    xmle = np.array([0.2, 0.2, 0.2, 0.2, 0.2])
    x_map_5d = xa_v + A_MAIN @ (xmle - xa_v)
    # Rodgers Eq 5.8 step at x_map
    grad_J_map = (2.0 / sa2) * (H @ (x_map_5d - xmle) + (x_map_5d - xa_v))
    # Paper Eq. 14 step at x_map: delta = (H + I)^-1 H (xmle - x_map) = A_MAIN (xmle - x_map)
    x_eq14_1 = xa_v + A_MAIN @ (xmle - xa_v)
    x_eq14_2 = x_eq14_1 + A_MAIN @ (xmle - x_eq14_1)
    x_eq14_20 = xa_v.copy()
    for _ in range(20):
        x_eq14_20 = x_eq14_20 + A_MAIN @ (xmle - x_eq14_20)
    print(f"  5D test ||grad J(x_MAP)||_2 = {np.linalg.norm(grad_J_map):.2e}")
    print(f"  5D Eq.(14) ||x_2 - x_MAP||_2 = {np.linalg.norm(x_eq14_2 - x_map_5d):.6f} | ||x_20 - x_MLE||_2 = {np.linalg.norm(x_eq14_20 - xmle):.2e}")
    # Also check Eqs. 13 vs 15 mismatch (Sf != 0)
    # Scalar example: K=1, Sy=1e-4, Sf=5e-5, Sa=1e-2
    K1, Sy1, Sf1, Sa1 = 1.0, 1e-4, 5e-5, 1e-2
    G13 = (K1**2 / Sy1 + 1.0 / Sa1) ** -1 * (K1 / Sy1)
    Spost_eq15 = (K1**2 / (Sy1 + Sf1) + 1.0 / Sa1) ** -1
    Var_G13_actual = G13**2 * (Sy1 + Sf1) + (1.0 - G13 * K1)**2 * Sa1
    print(f"  Eq.(13) vs Eq.(15) scalar (Sy=1e-4, Sf=5e-5, Sa=1e-2): Spost_eq15={Spost_eq15:.6e}, actual_Var(G13)={Var_G13_actual:.6e}, ratio={Var_G13_actual/Spost_eq15:.4f}")

print("\n== 3. Passing Control: Table 2 Row Sums & Jensen Smoothing Share ==")
t2 = [
    ("Sea Salt",     53.8, 39.4, 6.8),
    ("Sulfate",      57.6, 36.0, 6.4),
    ("Black Carbon", 93.4,  5.4, 1.2),
    ("Dust",         61.2, 33.1, 5.7),
    ("Insoluble",    49.5, 43.5, 7.0),
]
ImA = np.eye(5) - A_MAIN
ImA2 = ImA @ ImA
for i, (name, ap, ob, md) in enumerate(t2):
    row_sum = ap + ob + md
    obs_mod = ob / md
    jensen_lo = ImA2[i, i] / ImA[i, i] * 100.0
    print(f"  {name:12s}: sum={row_sum:.1f}%, Obs/Mod={obs_mod:.2f}, single-mat (I-A)^2/(I-A)={jensen_lo:.1f}% vs Table2 Prior={ap:.1f}%")

print("\n== 4. Normalized AOD Sy Scaling & Theoretical Hypergeometric Overlap ==")
# Delta method for r_j = tau_j / tau_440 at tau_440 = 0.105, sigma_tau = 0.01 (AERONET VIS)
tau440 = 0.105
sig_tau = 0.01
var_scale = 1.0 / (tau440 ** 2)
std_scale = 1.0 / tau440
print(f"  At tau_440={tau440}, 1/tau_440={std_scale:.3f}x std, 1/tau_440^2={var_scale:.2f}x variance inflation")
# Conservative DoF collapse if Sy -> 90.7x Sy (H -> H / var_scale)
if np.all(evals_main < 1.0):
    evals_H = np.linalg.eigvalsh(H)
    dof_orig = sum(lam / (1.0 + lam) for lam in evals_H)
    dof_scaled = sum((lam / var_scale) / (1.0 + lam / var_scale) for lam in evals_H)
    print(f"  DoF under uniform 1/tau_440^2 scaling: {dof_orig:.4f} -> {dof_scaled:.4f} (using A_MAIN H eigvals)")

# Hypergeometric theoretical expectation (distinguished from unobservable realized sample!)
N, K_tr, K_tv, n = 10000, 7000, 8500, 1500
e_tr = n * K_tr / N
sd_tr = math.sqrt(n * (K_tr / N) * (1 - K_tr / N) * (N - n) / (N - 1))
e_tv = n * K_tv / N
sd_tv = math.sqrt(n * (K_tv / N) * (1 - K_tv / N) * (N - n) / (N - 1))
# Exact log P(zero overlap with train) = log C(3000, 1500) - log C(10000, 1500)
def log_comb(a, b): return math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1)
log_p0_tr = log_comb(3000, 1500) - log_comb(10000, 1500)
log_p0_tv = log_comb(1500, 1500) - log_comb(10000, 1500)
print(f"  Theoretical hypergeometric (N=10000, n=1500 random): E[Train overlap]={e_tr:.1f} (SD={sd_tr:.2f}), E[Train+Val]={e_tv:.1f} (SD={sd_tv:.2f})")
print(f"  log10 P(0 train overlap) = {log_p0_tr/math.log(10):.1f}, log10 P(0 train+val overlap) = {log_p0_tv/math.log(10):.1f}")
print("  NOTE: Actual realized overlap is UNOBSERVABLE because code/dataset are not public.")

print("\n== 5. Ny-Alesund Two Coordinates Haversine Distance ==")
def hav_km(lat1, lon1, lat2, lon2):
    R = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = math.radians(lat2 - lat1), math.radians(lon2 - lon1)
    a = math.sin(dp / 2)**2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2)**2
    return 2 * R * math.asin(math.sqrt(a))
print(f"  (78.9 N, 11.5 E) vs (78.9 N, 11.9 E) = {hav_km(78.9, 11.5, 78.9, 11.9):.3f} km")

print("\n== 6. Log-normal cross-section ratio pi*r_eff^2 / (pi*<r^2>) = exp(3*(ln sigma)^2) ==")
for sig in [1.3, 1.5, 1.8, 2.0, 2.2]:
    s = math.log(sig)
    # Numerical check on fine log-radius grid
    r = np.exp(np.linspace(-12 * s, 12 * s, 40001))
    lnr = np.log(r)
    pdf = np.exp(-0.5 * (lnr / s) ** 2) / (r * s * math.sqrt(2 * math.pi))
    m2 = np.trapezoid(pdf * r**2, r)
    m3 = np.trapezoid(pdf * r**3, r)
    reff = m3 / m2
    ratio_num = (math.pi * reff**2) / (math.pi * m2)
    ratio_exact = math.exp(3.0 * s**2)
    print(f"  sigma={sig:.1f}: num={ratio_num:.6f}, exact={ratio_exact:.6f}, rel_err={abs(ratio_num-ratio_exact)/ratio_exact:.2e}")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
