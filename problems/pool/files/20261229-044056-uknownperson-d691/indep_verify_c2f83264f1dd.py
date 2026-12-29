import json, math, time, urllib.request
from fractions import Fraction as F
import numpy as np

t0 = time.perf_counter()
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)"}

print("== 1. Crossref Metadata (no corrigenda) ==")
for doi in ["10.3390/app11104411", "10.3389/frwa.2021.766338"]:
    cr = json.loads(urllib.request.urlopen(urllib.request.Request(f"https://api.crossref.org/works/{doi}", headers=hdr), timeout=20).read())["message"]
    print(f"  {doi}: {cr.get('title')} | Vol {cr.get('volume')}({cr.get('issue')}), {cr.get('page')} | update-to={cr.get('update-to')} | updated-by={cr.get('updated-by')}")
print("  NOTE: MDPI XML endpoint returned a JS-cookie HTML challenge page; not bypassed (primary PDF/HTML table transcription left unchecked).")

print("\n== 2. Independent Exact-Rational & NumPy OLS on Transcribed Tables 3-4 ==")
# Values transcribed from legacy-c2f83264f1dd original.json (not fetched from MDPI due to JS challenge)
nat = [
    (1570, "0.0131", "0.037"),
    (1570, "0.0263", "0.060"),
    (610,  "0.0151", "0.053"),
    (610,  "0.0302", "0.077"),
    (230,  "0.0157", "0.063"),
    (230,  "0.0314", "0.096"),
]
sand = [
    (621, "0.011", "0.004"),
    (650, "0.017", "0.007"),
    (699, "0.027", "0.013"),
    (574, "0.046", "0.023"),
]

def exact_ols(rows, printed, name):
    # Using exact Fraction normal equations via explicit cofactor inverse, cross-checked vs numpy.linalg.lstsq
    n = len(rows)
    X = [[F(k), F(u), F(1)] for k, u, _ in rows]
    y = [F(d) for _, _, d in rows]
    XtX = [[sum(X[r][i] * X[r][j] for r in range(n)) for j in range(3)] for i in range(3)]
    # 3x3 cofactor inverse
    a = XtX
    det = (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
         - a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
         + a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))
    inv = [
        [(a[1][1]*a[2][2]-a[1][2]*a[2][1])/det, -(a[0][1]*a[2][2]-a[0][2]*a[2][1])/det, (a[0][1]*a[1][2]-a[0][2]*a[1][1])/det],
        [-(a[1][0]*a[2][2]-a[1][2]*a[2][0])/det, (a[0][0]*a[2][2]-a[0][2]*a[2][0])/det, -(a[0][0]*a[1][2]-a[0][2]*a[1][0])/det],
        [(a[1][0]*a[2][1]-a[1][1]*a[2][0])/det, -(a[0][0]*a[2][1]-a[0][1]*a[2][0])/det, (a[0][0]*a[1][1]-a[0][1]*a[1][0])/det],
    ]
    W = [[sum(inv[i][j] * X[r][j] for j in range(3)) for i in range(3)] for r in range(n)]
    fit = [sum(W[r][i] * y[r] for r in range(n)) for i in range(3)]
    Xn = np.array([[float(v) for v in row] for row in X])
    yn = np.array([float(v) for v in y])
    fit_np, *_ = np.linalg.lstsq(Xn, yn, rcond=None)
    assert np.allclose([float(v) for v in fit], fit_np, rtol=1e-9, atol=1e-12)
    shifts = [sum(abs(W[r][i]) for r in range(n)) * F(1, 2000) for i in range(3)]
    def rms(c):
        return math.sqrt(sum((float(sum(X[r][j]*c[j] for j in range(3)) - y[r]))**2 for r in range(n)) / n)
    p = [F(v) for v in printed]
    res_p = [float(sum(X[r][j]*p[j] for j in range(3)) - y[r]) for r in range(n)]
    print(f"  [{name}]")
    print(f"    OLS fit: {[f'{float(v):.5g}' for v in fit]}")
    print(f"    L1 max shift (+-0.0005 on D): {[f'{float(v):.3g}' for v in shifts]}")
    print(f"    RMS: fit={rms(fit):.4f}, printed={rms(p):.4f}, K-flipped={rms([-p[0], p[1], p[2]]):.4f}")
    print(f"    Printed residuals (pred - obs): {[round(x, 4) for x in res_p]}")
    return fit

fit3 = exact_ols(nat, ("-1.2844e-5", "0.1040", "0.0675"), "Table 3 vs Eq. (1)")
fit4 = exact_ols(sand, ("-3.0807e-6", "0.5514", "-0.0041"), "Table 4 vs Eq. (2)")

print("\n== 3. Subset Variants & Natural-Core Velocity Confound ==")
for vname, rows_s in [("T3 low-rate (3 rows)", nat[::2]), ("T3 high-rate (3 rows)", nat[1::2])]:
    Xn = np.array([[float(k), float(u), 1.0] for k, u, _ in rows_s])
    yn = np.array([float(d) for _, _, d in rows_s])
    c_np, *_ = np.linalg.lstsq(Xn, yn, rcond=None)
    print(f"  {vname}: a={c_np[0]:.5g}, b={c_np[1]:.5g}, c={c_np[2]:.5g}")

# Confound using reported Q=0.02 & Q=0.04 pairs (1570 vs 230 mD)
b3 = float(fit3[1])
print(f"  Eq.(1) printed u term for 230 mD (0.0157->0.0314): {0.1040*(0.0314-0.0157):.4f} vs obs {0.096-0.063:.4f}")
print(f"  Q=0.02 (1570->230 mD): b3*du={b3*(0.0157-0.0131):.4f} / dD={0.063-0.037:.4f} ({b3*(0.0157-0.0131)/(0.063-0.037)*100:.1f}%)")
print(f"  Q=0.04 (1570->230 mD): b3*du={b3*(0.0314-0.0263):.4f} / dD={0.096-0.060:.4f} ({b3*(0.0314-0.0263)/(0.096-0.060)*100:.1f}%)")
# Pore velocity check on stated endpoint phi=0.31, Q=0.02, u=0.0131 and phi=0.26, Q=0.02, u=0.0157
for phi, Q, u in [(0.31, 0.02, 0.0131), (0.26, 0.02, 0.0157)]:
    A = Q / (phi * u)
    print(f"  Area check (phi={phi}, Q={Q}, u={u}): Q/(phi*u)={A:.3f} cm^2 (d={2*math.sqrt(A/math.pi):.3f} cm)")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
