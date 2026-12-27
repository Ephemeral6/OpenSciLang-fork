"""Independent checks for legacy-42b158233fbc (Dobler et al. 2026, TC 20, 2531-2555).

Usage: python -I -B check_dobler.py DATA_DIR
DATA_DIR holds tc-20-2531-2026.pdf (as paper.pdf) and the PANGAEA.982940 files
seasonal_variation_data.txt, displacement_2018_2023.txt, velocity_map.nc.
Needs numpy, h5py, pymupdf. All files are read as data only.
"""
import math, os, sys
from datetime import date
import numpy as np
import h5py
import pymupdf

sys.stdout.reconfigure(encoding="utf-8")
D = sys.argv[1]
fails = []
def req(c, msg):
    print(("  PASS " if c else "  FAIL ") + msg)
    if not c:
        fails.append(msg)

doc = pymupdf.open(os.path.join(D, "paper.pdf"))
def page_has(i, s):
    return s in doc[i - 1].get_text()

# ------------------------------------------------------------------ 1. SIA
print("[1] SIA equations (PDF p6 = journal p. 2536) and Table 2 (PDF p5)")
t6 = doc[5].get_text()
seg = t6[t6.index("udeform ="):t6.index("(4)") + 3]
print("  extracted:", " | ".join(seg.split("\n")))
req("n + 2" in seg and "n + 1" not in seg, "Eq.(2) prefactor is 2A/(n+2) (depth-averaged form)")
req("τ = −ρgH sin(α)" in seg, "Eq.(3) tau = -rho g H sin(alpha)")
req(page_has(5, "2.2 × 10−16") and page_has(5, "3 × 10−14"), "Table 2: A = 2.2e-16 Pa^-3 yr^-1, C = 3e-14 m Pa^-3 yr^-1")
req(page_has(24, "Fourth edi-") and page_has(24, "C2009-0-14802-X, 1994"), "reference list: 'Paterson 1994, Fourth edition' with DOI 10.1016/C2009-0-14802-X")
yr = 365.25 * 86400
A94 = 6.8e-24 * yr      # Paterson (1994) 0 degC, 6.8e-15 s^-1 kPa^-3 (literature value, not re-read here)
A10 = 2.4e-24 * yr      # Cuffey & Paterson (2010) 0 degC
print(f"  A(1994) = {A94:.3e}, A(2010) = {A10:.3e} Pa^-3 yr^-1, ratio 2.2e-16/A(2010) = {2.2e-16 / A10:.2f}")
req(abs(A94 - 2.2e-16) / 2.2e-16 < 0.05, "Table 2 A matches the 1994 (3rd ed.) value within 5 %, not the 2010 (4th ed.) value")
rho, g, n, A, C = 900.0, 9.81, 3, 2.2e-16, 3e-14
k_surf, k_avg = 2 * A / (n + 1), 2 * A / (n + 2)
print(f"  surface/avg prefactor ratio = {k_surf / k_avg:.4f}")
req(abs(k_surf / k_avg - 1.25) < 1e-12, "surface deformation velocity is 25 % above the depth-averaged form")
tau = -rho * g * 50 * math.sin(math.radians(10))
req(k_avg * tau ** n * 50 < 0, "with Eq.(3) sign and n=3, Eq.(2) gives a negative velocity for alpha>0")
share = lambda H: C / (C + k_avg * H)
Hlo = C * (1 / 0.877 - 1) / k_avg
Hhi = C * (1 / 0.818 - 1) / k_avg
print(f"  basal share C/(C+0.4AH): H=40 m {share(40):.3f}, 60 m {share(60):.3f}, 80 m {share(80):.3f}; 87.7 %..81.8 % <-> H = {Hlo:.1f}..{Hhi:.1f} m")
print(f"  same share with surface prefactor 0.5A: H={Hlo:.1f} m -> {C/(C+k_surf*Hlo):.3f}, H={Hhi:.1f} m -> {C/(C+k_surf*Hhi):.3f}")

# ------------------------------------------------------------------ 2. D1
print("[2] Eq. (D1) (PDF p22 = journal p. 2552)")
t22 = doc[21].get_text()
req("50.4 %" in t22 and "28.3 %" in t22 and "0.6 myr−1" in t22.replace("\n", " ").replace("myr−1in", "myr−1 in"), "Appendix D quotes 50.4 %, 28.3 %, 0.6 m/yr")
req("57 %, respectively" in t22.replace("\n", " ") and "0.8 myr−1" in t22, "Appendix D prints '57 %, respectively 0.8 m yr-1'")
rel = math.hypot(50.4, 28.3)
lo, hi = math.hypot(50.35, 28.25), math.hypot(50.45, 28.35)
print(f"  hypot(50.4, 28.3) = {rel:.3f} %, input-rounding box [{lo:.3f}, {hi:.3f}]; hypot(0.6,0.6) = {math.hypot(.6,.6):.4f}")
req(not (lo <= 57.5 and hi >= 56.5), "57 % (i.e. [56.5, 57.5)) is outside the box -> printed value is truncated, not rounded")
th = np.linspace(0, np.pi / 2, 10001)
vx, vy = np.cos(th), np.sin(th)
relv = np.sqrt((vx * vx * 0.504) ** 2 + (vy * vy * 0.283) ** 2)  # first-order sigma_v / v with sigma_x = r_x |vx|
absv = np.sqrt((vx * 0.6) ** 2 + (vy * 0.6) ** 2)
print(f"  first-order speed error: relative max {relv.max():.4f} (<= 0.504), absolute range [{absv.min():.4f}, {absv.max():.4f}]")
req(relv.max() <= 0.504 + 1e-12 and np.allclose(absv, 0.6), "first-order speed error <= max(r) and = 0.6 m/yr for all angles")
# alternative reading: expected norm of the error vector (dx, dy) with sigma 0.6 each
rng = np.random.default_rng(0)
e = rng.normal(0, 0.6, (2, 1_000_000))
print(f"  alternative reading: RMS norm of error vector = {np.sqrt(np.mean((e ** 2).sum(0))):.4f} (= sqrt(2)*0.6)")
t13 = doc[12].get_text().replace("\n", " ")
req("residual variance is 0.15 m," in t13, "Sect. 4.3.3 prints 'residual variance is 0.15 m'")

# ------------------------------------------------------------------ 3. D3 / Table 5 / Table 4
print("[3] Table 5 (PDF p14) and Eq. (D3)")
ws = doc[13].get_text("words")
rows = {}
for w in ws:
    if 110 <= w[1] <= 170:
        rows.setdefault(round(w[1] / 11), []).append(w)
t5 = []
for k in sorted(rows):
    ww = sorted(rows[k], key=lambda w: w[0])
    t = [float(w[4]) for w in ww if abs(w[0] - 364.5) < 3]
    nn = [int(w[4]) for w in ww if abs(w[0] - 411.1) < 3]
    uu = [float(w[4].lstrip("±")) for w in ww if w[4].startswith("±")]
    if t and nn and uu:
        t5.append((t[0], nn[0], uu[0]))
print("  rows (t, n, u):", t5)
req(len(t5) == 5 and sum(r[1] for r in t5) == 138, "Table 5 has 5 rows totalling 138 points (stake network n=12)")
d3 = math.sqrt(sum(n_ * u * u for _, n_, u in t5) / sum(r[1] for r in t5))
mean5 = sum(r[2] for r in t5) / 5
print(f"  Eq.(D3) weighted RMS = {d3:.4f} m/yr; unweighted mean of 5 rows = {mean5:.4f}")
req(round(d3, 2) == 0.31, "D3 reproduces 0.31 m/yr (Sect. 4.3.3)")
req(page_has(22, "0.31 cm."), "Appendix D prints '0.31 cm'")
req(page_has(16, "±0.23 myr−1"), "Conclusions print '±0.23 m yr-1'")
req(round(mean5, 2) == 0.23, "0.23 equals the unweighted mean of the five Table 5 values")
# D2 reproduction with position uncertainties 0.35 m (features) and 0.10 m (stakes)
pos = [0.35, 0.35, 0.35, 0.10, 0.10]
d2 = [math.sqrt(2) * p / t for p, (t, _, _) in zip(pos, t5)]
print("  D2 with integer years:", [round(x, 3) for x in d2])
req(all(round(x, 2) == r[2] for x, r in zip(d2, t5)), "positive control: D2 with t = 2,1,4,1,1 yr reproduces every Table 5 entry")
dates = [(date(2018, 9, 16), date(2020, 9, 8)), (date(2021, 9, 25), date(2022, 8, 23)),
         (date(2018, 9, 16), date(2022, 7, 10)), None, (date(2022, 8, 4), date(2023, 8, 8))]
dcal = []
for p, dd, (t, _, _) in zip(pos, dates, t5):
    tt = t if dd is None else (dd[1] - dd[0]).days / 365.25
    dcal.append(math.sqrt(2) * p / tt)
print("  D2 with calendar baselines (Table 1 dates):", [round(x, 3) for x in dcal])
d3c = math.sqrt(sum(r[1] * u * u for r, u in zip(t5, dcal)) / 138)
print(f"  D3 with calendar baselines = {d3c:.4f}")
req(round(dcal[1], 2) != 0.49 and round(d3c, 2) == 0.34, "negative control: calendar baselines change row 2 (0.54) and D3 (0.34)")
w4 = doc[10].get_text("words")
n4 = [int(w[4]) for w in w4 if abs(w[0] - 324.9) < 2 and 410 < w[1] < 540]
print("  Table 4 'Generated points' column:", n4, "sum", sum(n4))
req(sum(n4) == 176 and page_has(10, "176 velocity"), "Table 4 totals 176 incl. 39 margin points (stake network = 11), as in the text")

# ------------------------------------------------------------------ 4. 369 d
print("[4] Table 3 vs PANGAEA seasonal_variation_data.txt")
sv = {}
with open(os.path.join(D, "seasonal_variation_data.txt"), encoding="utf-8") as fh:
    next(fh)
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 6:
            sv.setdefault(p[1], {})[p[0]] = (float(p[4]), float(p[5]))
ds = ["2022-07-10", "2022-08-04", "2022-09-21", "2023-08-08"]
dd = [date.fromisoformat(s) for s in ds]
gaps = [(dd[1] - dd[0]).days, (dd[2] - dd[1]).days, (dd[3] - dd[1]).days]
print("  intervals (d):", gaps)
req(gaps == [25, 48, 369], "intervals are 25 d, 48 d and 369 d (caption says 365 d)")
req(page_has(11, "(365 d)"), "Table 3 caption prints '(365 d)'")
printed = {  # Table 3 (PDF p11, read by word coordinates): vJA, vAS, va
    "Brochkogel1": (3.37, 5.05, 3.14), "Brochkogel2": (3.44, 4.74, 3.03), "Brochkogel3": (4.52, 4.16, 3.22),
    "Brochkogel4": (4.62, 3.00, None), "Taschach1": (4.54, 2.21, 2.38), "Taschach2": (3.78, 2.39, 2.27),
    "Taschach3": (3.57, 3.85, 3.09), "Taschach4": (4.12, 3.97, 2.17), "Taschach5": (1.27, 1.52, 1.74),
    "Taschach6": (1.82, 3.84, 2.11), "Taschach7": (2.24, 3.49, 2.17), "Taschach8": (2.08, 1.95, 1.77)}
w11 = " ".join(w[4] for w in doc[10].get_text("words"))
req(all(f"{v:.2f}" in w11 for t in printed.values() for v in t if v is not None), "all 35 transcribed Table 3 values occur on PDF p11")
def dist(a, b):
    return math.hypot(b[0] - a[0], b[1] - a[1])
err = {"JA": [], "AS": [], "a_1yr": [], "a_369": []}
for s, (pja, pas, pa) in printed.items():
    P = sv[s]
    vja = dist(P[ds[0]], P[ds[1]]) / (25 / 365)
    vas = dist(P[ds[1]], P[ds[2]]) / (48 / 365)
    err["JA"].append(vja - pja); err["AS"].append(vas - pas)
    if pa is not None:
        da = dist(P[ds[1]], P[ds[3]])
        err["a_1yr"].append(da / 1.0 - pa); err["a_369"].append(da / (369 / 365) - pa)
for k, v in err.items():
    v = np.array(v)
    print(f"  {k:>6}: n={v.size} max|diff|={np.abs(v).max():.4f} mean diff={v.mean():+.4f}")
req(np.abs(err["JA"]).max() < 0.011 and np.abs(err["AS"]).max() < 0.011, "summer columns reproduce with day counts 25 d / 48 d (|diff| < 0.011)")
req(np.abs(err["a_1yr"]).max() < 0.006 and np.abs(err["a_369"]).min() > 0.015, "annual column = 369-d displacement / 1.0 yr; dividing by 369/365 misses every stake by > 0.015")
print(f"  systematic overstatement 369/365 - 1 = {369 / 365 - 1:.4%}")

# ------------------------------------------------------------------ 5. NetCDF
print("[5] velocity_map.nc")
with h5py.File(os.path.join(D, "velocity_map.nc"), "r") as f:
    X, Y = f["x"][:], f["y"][:]
    E, N = f["east_vel"][:], f["north_vel"][:]
    gt = f["utm32n"].attrs["GeoTransform"]
    gt = gt.decode() if isinstance(gt, bytes) else gt
    xs, ys = f["x"].attrs["standard_name"], f["y"].attrs["standard_name"]
    xs = xs.decode() if isinstance(xs, bytes) else xs
print(f"  x ({xs}): {X.min():.0f}..{X.max():.0f}; y: {Y.min():.0f}..{Y.max():.0f}; GeoTransform '{gt}'; arrays {E.shape}")
req(5.19e6 < X.min() and Y.max() < 6.5e5, "variable 'x' (projection_x_coordinate) holds Northing, 'y' holds Easting")
g = [float(v) for v in gt.split()]
req(g[5] < 0 and np.all(np.diff(X) > 0), "GeoTransform declares descending northing rows, stored northing axis ascends")
spd = np.hypot(E, N) * yr
print(f"  map speed (m/yr): median {np.nanmedian(spd):.2f}, max {np.nanmax(spd):.2f}")
pts = []
with open(os.path.join(D, "displacement_2018_2023.txt"), encoding="utf-8") as fh:
    next(fh)
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 12:
            t0, t1 = date.fromisoformat(p[0]), date.fromisoformat(p[6])
            e0, n0, e1, n1 = map(float, (p[4], p[5], p[10], p[11]))
            dt = (t1 - t0).days / 365.25
            pts.append(((e0 + e1) / 2, (n0 + n1) / 2, (e1 - e0) / dt, (n1 - n0) / dt))
pts = np.array(pts)
print("  displacement vectors:", len(pts))
def sample(ascending):
    out = []
    for e, nn_, ve, vn in pts:
        j = int(np.argmin(np.abs(Y - e)))            # easting index (second axis)
        if ascending:
            i = int(np.argmin(np.abs(X - nn_)))      # stored ascending northing
        else:
            i = int(round((g[3] - nn_) / -g[5] - 0.5))  # GeoTransform row (north at row 0)
        if 0 <= i < E.shape[0]:
            out.append((vn, N[i, j] * yr, ve, E[i, j] * yr))
    return np.array(out)
for asc in (True, False):
    s = sample(asc)
    ok = np.isfinite(s).all(1)
    rn = np.corrcoef(s[ok, 0], s[ok, 1])[0, 1]
    re_ = np.corrcoef(s[ok, 2], s[ok, 3])[0, 1]
    print(f"  {'ascending (stored)' if asc else 'GeoTransform rows '}: n={ok.sum()} R_north={rn:+.3f} R_east={re_:+.3f}")
    if asc:
        req(rn > 0.8 and re_ > 0.8, "positive control: stored ascending order matches the point velocities")
    else:
        req(rn < 0.3, "GeoTransform row order does not match the point velocities")

print("\nFAILED:" if fails else "\nall checks passed", fails if fails else "")
